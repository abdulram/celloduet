# Same DE pipeline as script 03, applied to the ACSA-2+ fraction (samples 7-12), for use as a control contrast.
suppressMessages({library(DESeq2)})
set.seed(20261201)
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
root <- dirname(here); repo <- dirname(root)
od <- file.path(root, "results/differential_expression")
m <- read.delim(gzfile(file.path(repo, "sorted_glia_55ZS67/data/55ZS67-expression-matrix.tsv.gz")), check.names = FALSE)
m <- m[!grepl("^ERCC", m$gene_id), ]
S <- paste0("55ZS67_", 7:12)
cnt <- round(as.matrix(m[, paste0(S, "_count")])); colnames(cnt) <- S; rownames(cnt) <- m$gene_id
cd <- data.frame(row.names = S, treatment = factor(rep(c("NTC","Spp1"), each = 3), levels = c("NTC","Spp1")))
keep <- rowSums(cnt >= 10) >= 3
cat("ACSA2 genes tested:", sum(keep), "\n")
dds <- DESeqDataSetFromMatrix(cnt[keep, ], cd, ~ treatment)
dds <- DESeq(dds, quiet = TRUE)
res <- results(dds, name = "treatment_Spp1_vs_NTC", alpha = 0.05)
vsd <- vst(dds, blind = TRUE)
a <- m[match(rownames(res), m$gene_id), ]
out <- data.frame(gene_id = rownames(res), gene_name = a$gene_name, gene_biotype = a$gene_biotype,
                  baseMean = res$baseMean, log2FC = res$log2FoldChange, lfcSE = res$lfcSE,
                  stat = res$stat, pvalue = res$pvalue, padj = res$padj)
write.table(out[order(out$pvalue), ], file.path(od, "complete_differential_expression_ACSA2.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
write.table(data.frame(gene_id = rownames(vsd), assay(vsd)), file.path(od, "vst_ACSA2.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
cat("ACSA2 padj<0.05:", sum(out$padj < 0.05, na.rm = TRUE), "\n")
