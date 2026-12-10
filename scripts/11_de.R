#!/usr/bin/env Rscript
# Phase 2b: pseudobulk DE, AD vs NCI, per cell type + celltype:diagnosis interaction.
# Usage: Rscript 11_de.R <layer: decontX|counts> <covset: base|batch|contam|ambient|stress> [min_nuclei=10] [drop_donor|""] [hpconly]
# Outputs results/tables/de/<tag>/{DE_microglia,DE_BAM,DE_interaction}[_bothregions].tsv
suppressMessages({library(edgeR); library(limma); library(data.table)})
# Donor random effect via limma::duplicateCorrelation (block = donor), not dream: lme4 in this env is ABI-broken
# (conda build vs Matrix 1.7-6) and building it from source was not permitted. See notes/decisions.md.
set.seed(0)
a <- commandArgs(TRUE); layer <- ifelse(length(a) >= 1, a[1], "decontX"); covset <- ifelse(length(a) >= 2, a[2], "base")
minN <- ifelse(length(a) >= 3, as.integer(a[3]), 10L); drop <- ifelse(length(a) >= 4, a[4], "")
hpc_only <- length(a) >= 5 && a[5] == "hpconly"  # LODO runs: hippocampus models only
minCount <- as.numeric(Sys.getenv("DE_MIN_COUNT", "5"))  # filterByExpr min.count; primary = 5 (user decision), 10 = edgeR default (sensitivity)
root <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), ".."))
pbsub <- Sys.getenv("PB_SUBDIR", "pseudobulk"); pbdir <- file.path(root, "data/processed", pbsub)  # PB_SUBDIR=pseudobulk_bamstrict for the BAM-strict sensitivity
tag <- paste0(ifelse(pbsub == "pseudobulk", "", paste0(sub("pseudobulk_", "", pbsub), "_")), layer, "_", covset, "_min", minN, "_mc", minCount, ifelse(drop == "", "", paste0("_drop_", gsub(" ", "", drop))))
out <- file.path(root, "results/tables/de", tag); dir.create(out, recursive = TRUE, showWarnings = FALSE)
pb <- as.matrix(data.frame(fread(file.path(pbdir, paste0("pb_", layer, ".tsv.gz"))), row.names = 1, check.names = FALSE))
cd <- data.frame(fread(file.path(pbdir, "pb_coldata.tsv")))
pct <- data.frame(fread(file.path(pbdir, "pct_expressing.tsv.gz")), check.names = FALSE); rownames(pct) <- pct[[1]]
cd <- cd[cd$n_nuclei >= minN & cd$donor != drop, ]
cd$diagnosis <- factor(cd$diagnosis, levels = c("NCI", "AD")); cd$sex <- factor(cd$sex)
cd$celltype <- factor(cd$celltype, levels = c("microglia", "BAM"))
cd$region <- factor(ifelse(cd$region == "Hippocampus", "Hpc", "Ctx"), levels = c("Hpc", "Ctx"))
cd$age_z <- as.numeric(scale(cd$age)); cd$contam_z <- as.numeric(scale(cd$median_contam))
cd$ambient_z <- as.numeric(scale(log(cd$glial_ambient_frac + 1e-4)))  # scaled over all samples in run
cd$batch <- factor(cd$batch_prefix)
if (covset == "stress") {  # library-level global stress score from non-myeloid cells (scripts/43_donor_stress_score.py)
  ss <- fread(file.path(root, "data/processed/library_stress_score.tsv")); cd$stress_z <- as.numeric(scale(ss$stress_score[match(cd$gsm, ss$gsm)]))
}
cd$donor <- factor(cd$donor); rownames(cd) <- cd$sample
covs <- switch(covset, base = "sex + age_z", batch = "sex + age_z + batch", contam = "sex + age_z + contam_z", ambient = "sex + age_z + ambient_z", stress = "sex + age_z + stress_z")

fit_limma <- function(y, form, s, block = NULL) {
  X <- model.matrix(form, s)
  if (is.null(block)) {
    v <- voomWithQualityWeights(y, X); return(list(fit = eBayes(lmFit(v, X)), rho = NA))
  }
  v <- voomWithQualityWeights(y, X)
  dc <- duplicateCorrelation(v, X, block = block)
  v <- voomWithQualityWeights(y, X, block = block, correlation = dc$consensus)
  dc <- duplicateCorrelation(v, X, block = block)
  list(fit = eBayes(lmFit(v, X, block = block, correlation = dc$consensus)), rho = dc$consensus)
}
add_cols <- function(tt, fit, coef, ct, regions) {
  se <- fit$stdev.unscaled[rownames(tt), coef] * sqrt(fit$s2.post[match(rownames(tt), rownames(fit$coefficients))])
  res <- data.frame(gene = rownames(tt), logFC = tt$logFC, SE = se, t = tt$t, P = tt$P.Value, FDR = tt$adj.P.Val, AveExpr = tt$AveExpr)
  for (ctt in ct) for (dx in c("AD", "NCI")) {
    cols <- paste(ctt, regions, dx, sep = "|"); cols <- cols[cols %in% colnames(pct)]
    res[[paste0("pct_", ctt, "_", dx)]] <- rowMeans(pct[res$gene, cols, drop = FALSE])
  }
  res[order(res$P), ]
}
log <- c()
run_ct <- function(ct, regs) {
  s <- cd[cd$celltype == ct & cd$region %in% regs, ]; s <- droplevels(s)
  y <- DGEList(pb[, s$sample]); keep <- filterByExpr(y, group = s$diagnosis, min.count = minCount); y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
  both <- length(regs) == 2
  form <- as.formula(paste("~ diagnosis +", covs, if (both) "+ region" else ""))
  ff <- fit_limma(y, form, s, if (both) s$donor else NULL); fit <- ff$fit
  tt <- topTable(fit, coef = "diagnosisAD", number = Inf, sort.by = "none")
  log <<- c(log, sprintf("%s %s: %d samples (AD %d / NCI %d), %d genes, FDR<0.1: %d, FDR<0.05: %d, donor corr: %s", ct, paste(regs, collapse = "+"),
    ncol(y), sum(s$diagnosis == "AD"), sum(s$diagnosis == "NCI"), nrow(y), sum(tt$adj.P.Val < 0.1), sum(tt$adj.P.Val < 0.05), signif(ff$rho, 3)))
  list(res = add_cols(tt, fit, "diagnosisAD", ct, c("Hippocampus", "Superior frontal cortex")[c(TRUE, both)]), keep = rownames(y))
}
run_int <- function(regs, genes) {
  s <- droplevels(cd[cd$region %in% regs, ])
  y <- calcNormFactors(DGEList(pb[genes, s$sample]))
  form <- as.formula(paste("~ celltype * diagnosis +", covs, if (length(regs) == 2) "+ region" else ""))
  ff <- fit_limma(y, form, s, s$donor); fit <- ff$fit
  coef <- "celltypeBAM:diagnosisAD"
  tt <- topTable(fit, coef = coef, number = Inf, sort.by = "none")
  log <<- c(log, sprintf("interaction %s: %d samples, %d genes, FDR<0.1: %d, donor corr: %s", paste(regs, collapse = "+"), ncol(y), nrow(y), sum(tt$adj.P.Val < 0.1), signif(ff$rho, 3)))
  add_cols(tt, fit, coef, c("microglia", "BAM"), c("Hippocampus", "Superior frontal cortex")[c(TRUE, length(regs) == 2)])
}
for (regs in if (hpc_only) list(c("Hpc")) else list(c("Hpc"), c("Hpc", "Ctx"))) {
  sfx <- if (length(regs) == 2) "_bothregions" else ""
  mg <- run_ct("microglia", regs); bam <- run_ct("BAM", regs)
  fwrite(mg$res, file.path(out, paste0("DE_microglia", sfx, ".tsv")), sep = "\t")
  fwrite(bam$res, file.path(out, paste0("DE_BAM", sfx, ".tsv")), sep = "\t")
  fwrite(run_int(regs, intersect(mg$keep, bam$keep)), file.path(out, paste0("DE_interaction", sfx, ".tsv")), sep = "\t")
}
fwrite(cd, file.path(out, "samples_used.tsv"), sep = "\t")
writeLines(c(paste("layer:", layer, "| covariates:", covs, "| min nuclei:", minN, "| filterByExpr min.count:", minCount, "| dropped donor:", drop), log), file.path(out, "summary.txt"))
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
cat(log, sep = "\n")
