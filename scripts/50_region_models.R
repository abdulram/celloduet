#!/usr/bin/env Rscript
# Phase 6a: region-specific AD vs NCI effects. Cortex-only per-cell-type models (~ diagnosis + sex + age_z; no block, one sample per donor),
# plus a diagnosis x region interaction on the both-region data (donor block). Compared with the hippocampus models.
suppressMessages({library(edgeR); library(limma); library(data.table)})
root <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), ".."))
pbdir <- file.path(root, "data/processed/pseudobulk"); tab <- file.path(root, "results/tables"); out <- file.path(tab, "region"); dir.create(out, showWarnings = FALSE)
pb <- as.matrix(data.frame(fread(file.path(pbdir, "pb_decontX.tsv.gz")), row.names = 1, check.names = FALSE))
cd <- data.frame(fread(file.path(pbdir, "pb_coldata.tsv"))); cd <- cd[cd$n_nuclei >= 10, ]
cd$diagnosis <- factor(cd$diagnosis, levels = c("NCI", "AD")); cd$sex <- factor(cd$sex); cd$age_z <- as.numeric(scale(cd$age))
cd$region <- factor(ifelse(cd$region == "Hippocampus", "Hpc", "Ctx"), levels = c("Hpc", "Ctx"))
log <- c()
for (ct in c("microglia", "BAM")) {
  s <- cd[cd$celltype == ct, ]; log <- c(log, sprintf("%s: Hpc AD %d NCI %d | Ctx AD %d NCI %d", ct, sum(s$region == "Hpc" & s$diagnosis == "AD"), sum(s$region == "Hpc" & s$diagnosis == "NCI"), sum(s$region == "Ctx" & s$diagnosis == "AD"), sum(s$region == "Ctx" & s$diagnosis == "NCI")))
  y0 <- DGEList(pb[, s$sample]); k <- filterByExpr(y0, group = s$diagnosis, min.count = 5); y0 <- calcNormFactors(y0[k, , keep.lib.sizes = FALSE])
  # cortex only
  c1 <- s[s$region == "Ctx", ]
  if (min(table(c1$diagnosis)) >= 3) {
    X <- model.matrix(~ diagnosis + age_z, c1)  # sex dropped: too few cortex samples per level
    v <- voomWithQualityWeights(y0[, c1$sample], X); f <- eBayes(lmFit(v, X)); d <- topTable(f, coef = "diagnosisAD", number = Inf, sort.by = "none")
    fwrite(data.table(gene = rownames(d), logFC = d$logFC, t = d$t, P = d$P.Value, FDR = d$adj.P.Val), file.path(out, paste0("DE_", ct, "_cortex.tsv")), sep = "\t")
    log <- c(log, sprintf("  cortex-only %s: %d samples, %d genes, FDR<0.1 %d", ct, nrow(c1), nrow(d), sum(d$adj.P.Val < 0.1)))
  }
  # diagnosis x region interaction (donor block)
  X <- model.matrix(~ diagnosis * region + sex + age_z, s)
  v <- voomWithQualityWeights(y0, X); r <- duplicateCorrelation(v, X, block = s$donor)$consensus
  v <- voomWithQualityWeights(y0, X, block = s$donor, correlation = r); r <- duplicateCorrelation(v, X, block = s$donor)$consensus
  f <- eBayes(lmFit(v, X, block = s$donor, correlation = r)); d <- topTable(f, coef = "diagnosisAD:regionCtx", number = Inf, sort.by = "none")
  fwrite(data.table(gene = rownames(d), logFC = d$logFC, t = d$t, P = d$P.Value, FDR = d$adj.P.Val)[order(P)], file.path(out, paste0("DE_", ct, "_dx_x_region.tsv")), sep = "\t")
  log <- c(log, sprintf("  dx x region %s: %d genes, FDR<0.1 %d, rho %.3f", ct, nrow(d), sum(d$adj.P.Val < 0.1), r))
}
writeLines(log, file.path(out, "summary.txt")); cat(log, sep = "\n")
