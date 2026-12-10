#!/usr/bin/env Rscript
# Phase 2d: DESeq2 on hippocampus pseudobulk (decontX layer), ~ sex + age_z + diagnosis, per cell type (sensitivity).
suppressMessages({library(DESeq2); library(edgeR); library(data.table)})
set.seed(0)
root <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), ".."))
pbdir <- file.path(root, "data/processed/pseudobulk"); out <- file.path(root, "results/tables/de/deseq2_decontX_min10_mc5"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
pb <- as.matrix(data.frame(fread(file.path(pbdir, "pb_decontX.tsv.gz")), row.names = 1, check.names = FALSE))
cd <- data.frame(fread(file.path(pbdir, "pb_coldata.tsv"))); cd <- cd[cd$n_nuclei >= 10 & cd$region == "Hippocampus", ]
cd$diagnosis <- factor(cd$diagnosis, levels = c("NCI", "AD")); cd$sex <- factor(cd$sex); cd$age_z <- as.numeric(scale(cd$age))
for (ct in c("microglia", "BAM")) {
  s <- cd[cd$celltype == ct, ]; m <- pb[, s$sample]
  keep <- filterByExpr(DGEList(m), group = s$diagnosis, min.count = 5)
  dds <- DESeq(DESeqDataSetFromMatrix(m[keep, ], s, ~ sex + age_z + diagnosis), quiet = TRUE)
  r <- results(dds, name = "diagnosis_AD_vs_NCI")
  r <- data.frame(gene = rownames(r), log2FC = r$log2FoldChange, SE = r$lfcSE, stat = r$stat, P = r$pvalue, FDR = r$padj, baseMean = r$baseMean)
  fwrite(r[order(r$P), ], file.path(out, paste0("DESeq2_", ct, ".tsv")), sep = "\t")
  cat(ct, ncol(m), "samples,", sum(keep), "genes, FDR<0.1:", sum(r$FDR < 0.1, na.rm = TRUE), "\n")
}
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
