#!/usr/bin/env Rscript
# Phase 5b: AD vs NCI pseudobulk DE for non-myeloid cell types (raw counts; data/processed/pseudobulk_global), same design as 11_de.R:
# limma-voom + voomWithQualityWeights, filterByExpr min.count 5, >= 10 nuclei; ~ diagnosis + sex + age_z (hippocampus),
# + region with donor block via duplicateCorrelation (both regions). Output results/tables/de_global/DE_<celltype>_<model>.tsv
suppressMessages({library(edgeR); library(limma); library(data.table)})
root <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), ".."))
pbd <- file.path(root, "data/processed/pseudobulk_global"); out <- file.path(root, "results/tables/de_global"); dir.create(out, showWarnings = FALSE)
pb <- as.matrix(data.frame(fread(file.path(pbd, "pb_counts.tsv.gz")), row.names = 1, check.names = FALSE))
cd <- data.frame(fread(file.path(pbd, "pb_coldata.tsv"))); cd <- cd[cd$n_nuclei >= 10, ]
cd$diagnosis <- factor(cd$diagnosis, levels = c("NCI", "AD")); cd$sex <- factor(cd$sex); cd$age_z <- as.numeric(scale(cd$age)); cd$region <- factor(cd$region)
summ <- c()
for (ct in sort(unique(cd$celltype))) for (mod in c("hippocampus", "bothregions")) {
  s <- cd[cd$celltype == ct & (mod == "bothregions" | cd$region == "Hippocampus"), ]
  X <- if (mod == "hippocampus") model.matrix(~ diagnosis + sex + age_z, s) else model.matrix(~ diagnosis + sex + age_z + region, s)
  y <- DGEList(pb[, s$sample]); k <- filterByExpr(y, design = X, min.count = 5); y <- calcNormFactors(y[k, , keep.lib.sizes = FALSE])
  v <- voomWithQualityWeights(y, X)
  if (mod == "bothregions") {
    r <- duplicateCorrelation(v, X, block = s$donor)$consensus; v <- voomWithQualityWeights(y, X, block = s$donor, correlation = r)
    r <- duplicateCorrelation(v, X, block = s$donor)$consensus; f <- eBayes(lmFit(v, X, block = s$donor, correlation = r))
  } else { r <- NA; f <- eBayes(lmFit(v, X)) }
  d <- topTable(f, coef = "diagnosisAD", number = Inf, sort.by = "none")
  d <- data.table(gene = rownames(d), logFC = d$logFC, AveExpr = d$AveExpr, t = d$t, P = d$P.Value, FDR = d$adj.P.Val)[order(P)]
  fwrite(d, file.path(out, sprintf("DE_%s_%s.tsv", ct, mod)), sep = "\t")
  summ <- c(summ, sprintf("%-16s %-12s samples %2d donors %2d genes %5d FDR<0.1 %4d rho %s", ct, mod, nrow(s), length(unique(s$donor)), nrow(d), sum(d$FDR < 0.1), round(r, 3)))
}
writeLines(summ, file.path(out, "summary.txt")); cat(summ, sep = "\n")
