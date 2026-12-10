#!/usr/bin/env Rscript
# Phase 7b: SEA-AD MTG replication DE, mirroring 11_de.R (limma-voom + voomWithQualityWeights, filterByExpr min.count 5, >= 10 nuclei).
# Donor-level pseudobulk (10x v3.1 and Multiome summed per donor; multiome fraction as covariate). Neurotypical-reference donors excluded.
# Contrasts: (1) binary AD = ADNC Intermediate/High & Dementia vs control = ADNC Not AD/Low & No dementia (closest to Yang AD vs NCI);
#            (2) continuous ADNC (0-3) across all donors. Interaction ~ celltype * contrast with donor block (duplicateCorrelation).
# Covariates: sex, age (90+ coded 90, z), PMI (z), multiome fraction. Covset "agonal" (arg 1) adds brain pH (z) and RIN (z), donors with both recorded.
# Usage: Rscript 32_seaad_de.R [base|agonal]
suppressMessages({library(edgeR); library(limma); library(data.table)})
root <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), ".."))
cv <- commandArgs(TRUE)[1]; if (is.na(cv)) cv <- "base"
dd <- file.path(root, "data/processed/seaad"); out <- file.path(root, "results/tables/seaad", cv); dir.create(out, recursive = TRUE, showWarnings = FALSE)
pb <- as.matrix(data.frame(fread(file.path(dd, "pb_counts.tsv.gz")), row.names = 1, check.names = FALSE))
cd <- fread(file.path(dd, "pb_coldata.tsv"))
cd <- cd[!(`Neurotypical reference` %in% c(TRUE, "True"))]
cd[, multi := as.integer(method != "10Xv3.1") * n_nuclei]
D <- cd[, .(n_nuclei = sum(n_nuclei), multi_frac = sum(multi) / sum(n_nuclei), samples = list(sample)),
        by = .(donor = `Donor ID`, celltype, sex = Sex, age = `Age at Death`, pmi = PMI, ph = `Brain pH`, rin = RIN,
               adnc = `Overall AD neuropathological Change`, cog = `Cognitive Status`, apoe = `APOE Genotype`)]
M <- sapply(D$samples, function(s) rowSums(pb[, s, drop = FALSE])); colnames(M) <- D[, paste(donor, celltype, sep = "|")]
D[, sample := colnames(M)]
D[, age_n := as.numeric(sub("90\\+", "90", sub(" .*", "", as.character(age))))]
D[, adnc_n := c(`Not AD` = 0, Low = 1, Intermediate = 2, High = 3)[as.character(adnc)]]
D[, group := fifelse(adnc %in% c("Intermediate", "High") & cog == "Dementia", "AD", fifelse(adnc %in% c("Not AD", "Low") & cog == "No dementia", "CTRL", NA_character_))]
D <- D[n_nuclei >= 10]
D[, `:=`(ph_n = suppressWarnings(as.numeric(as.character(ph))), rin_n = suppressWarnings(as.numeric(as.character(rin))))]
if (cv == "agonal") D <- D[!is.na(ph_n) & !is.na(rin_n)]
D <- D[!is.na(suppressWarnings(as.numeric(as.character(pmi))))]
D[, `:=`(age_z = as.numeric(scale(age_n)), pmi_z = as.numeric(scale(as.numeric(as.character(pmi)))), ph_z = as.numeric(scale(ph_n)), rin_z = as.numeric(scale(rin_n)), sex = factor(sex))]
cov <- if (cv == "agonal") "sex + age_z + pmi_z + multi_frac + ph_z + rin_z" else "sex + age_z + pmi_z + multi_frac"
fwrite(D[, !"samples"], file.path(out, "seaad_donor_samples.tsv"), sep = "\t")
fit1 <- function(y, X, block = NULL) {
  if (is.null(block)) { v <- voomWithQualityWeights(y, X); return(eBayes(lmFit(v, X))) }
  v <- voomWithQualityWeights(y, X); r <- duplicateCorrelation(v, X, block = block)$consensus
  v <- voomWithQualityWeights(y, X, block = block, correlation = r); r <- duplicateCorrelation(v, X, block = block)$consensus
  f <- eBayes(lmFit(v, X, block = block, correlation = r)); f$rho <- r; f
}
tt <- function(f, coef, tag) {
  d <- topTable(f, coef = coef, number = Inf, sort.by = "none", confint = TRUE)
  d <- data.table(gene = rownames(d), d)[, .(gene, logFC, CI.L, CI.R, AveExpr, t, P = P.Value, FDR = adj.P.Val)]
  d[, SE := logFC / t]; fwrite(d[order(P)], file.path(out, paste0("DE_", tag, ".tsv")), sep = "\t")
  cat(sprintf("%-40s genes %5d  FDR<0.1 %4d  FDR<0.05 %4d\n", tag, nrow(d), sum(d$FDR < 0.1), sum(d$FDR < 0.05))); d
}
summ <- capture.output({
  print(D[, .N, by = .(celltype, group)][order(celltype, group)]); print(D[, .N, by = .(celltype, adnc)][order(celltype, adnc)])
  keepg <- list()
  for (ct in c("microglia", "BAM")) {
    for (con in c("binary", "adnc")) {
      s <- if (con == "binary") D[celltype == ct & !is.na(group)] else D[celltype == ct & !is.na(adnc_n)]
      s[, group := factor(group, levels = c("CTRL", "AD"))]
      X <- model.matrix(as.formula(paste("~", if (con == "binary") "group" else "adnc_n", "+", cov)), s)
      y <- DGEList(M[, s$sample]); k <- filterByExpr(y, design = X, min.count = 5); y <- calcNormFactors(y[k, , keep.lib.sizes = FALSE])
      keepg[[paste(ct, con)]] <- rownames(y)
      tt(fit1(y, X), if (con == "binary") "groupAD" else "adnc_n", paste0(ct, "_", con))
    }
  }
  for (con in c("binary", "adnc")) {
    s <- if (con == "binary") D[!is.na(group)] else D[!is.na(adnc_n)]
    s <- s[donor %in% s[, .N, by = donor][N == 2, donor]]   # donors with both cell types (paired, as in Yang interaction)
    s[, `:=`(group = factor(group, levels = c("CTRL", "AD")), celltype = factor(celltype, levels = c("microglia", "BAM")))]
    X <- model.matrix(as.formula(paste("~ celltype *", if (con == "binary") "group" else "adnc_n", "+ celltype:(", cov, ")")), s)
    g <- intersect(keepg[[paste("microglia", con)]], keepg[[paste("BAM", con)]])
    y <- calcNormFactors(DGEList(M[g, s$sample]))
    f <- fit1(y, X, block = s$donor); cat("interaction", con, "donors", uniqueN(s$donor), "rho", round(f$rho, 3), "\n")
    tt(f, if (con == "binary") "celltypeBAM:groupAD" else "celltypeBAM:adnc_n", paste0("interaction_", con))
  }
})
writeLines(summ, file.path(out, "summary.txt")); cat(summ, sep = "\n")
