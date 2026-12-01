# Differential expression, CD11b+ fraction: Spp1 L2-siRNA vs NTC (positive log2FC = higher in Spp1-siRNA).
suppressMessages({library(DESeq2); library(edgeR); library(limma)})
set.seed(20261201)
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
root <- dirname(here); repo <- dirname(root)
od <- file.path(root, "results/differential_expression"); dir.create(od, FALSE, TRUE)

m <- read.delim(gzfile(file.path(repo, "sorted_glia_55ZS67/data/55ZS67-expression-matrix.tsv.gz")), check.names = FALSE)
m <- m[!grepl("^ERCC", m$gene_id), ]
S <- paste0("55ZS67_", 1:6)
cnt <- round(as.matrix(m[, paste0(S, "_count")])); colnames(cnt) <- S; rownames(cnt) <- m$gene_id
ann <- data.frame(gene_id = m$gene_id, gene_name = m$gene_name, gene_biotype = m$gene_biotype)
meta <- read.delim(file.path(root, "metadata/sample_metadata.tsv"))
meta <- meta[match(S, meta$sample), ]
cd <- data.frame(row.names = S, treatment = factor(meta$treatment, levels = c("NTC", "Spp1")),
                 pct_unmapped = meta$pct_unmapped, pct_assigned = meta$pct_assigned_of_unique)

# carry-over covariate: mean log2 CPM z-score of frozen contamination panels (astro, oligo, endothelial, BAM)
sl <- read.delim(file.path(root, "gene_sets/hypothesis_gene_sets_long.tsv"))
cid <- unique(sl$ensembl_gene_id[sl$module %in% c("CT_astrocyte", "CT_oligodendrocyte", "CT_endothelial", "ST_BAM")])
lc <- log2(t(t(cnt) / colSums(cnt)) * 1e6 + 1)[intersect(cid, rownames(cnt)), ]
lc <- lc[rowMeans(lc) > 1, ]
cd$carryover <- as.numeric(scale(colMeans(t(scale(t(lc))))))
write.table(data.frame(sample = S, cd), file.path(od, "design_covariates_CD11b.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

keep <- rowSums(cnt >= 10) >= 3
cat("genes tested:", sum(keep), "of", nrow(cnt), "\n")
cntk <- cnt[keep, ]

run_deseq <- function(design, coef = "treatment_Spp1_vs_NTC", data = cd, counts = cntk) {
  dds <- DESeqDataSetFromMatrix(counts, data, design)
  dds <- DESeq(dds, quiet = TRUE)
  list(dds = dds, res = results(dds, name = coef, alpha = 0.05))
}
prim <- run_deseq(~ treatment)
dds <- prim$dds; res <- prim$res
shr <- lfcShrink(dds, coef = "treatment_Spp1_vs_NTC", type = "normal", quiet = TRUE)
nc <- counts(dds, normalized = TRUE)
vsd <- vst(dds, blind = TRUE)
write.table(data.frame(gene_id = rownames(vsd), assay(vsd)), file.path(od, "vst_CD11b.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(data.frame(gene_id = rownames(nc), nc), file.path(od, "normalized_counts_CD11b_DESeq2.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(data.frame(sample = S, size_factor = sizeFactors(dds)), file.path(od, "size_factors_CD11b.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# edgeR QL
y <- DGEList(cntk); y <- calcNormFactors(y); des <- model.matrix(~ treatment, cd)
y <- estimateDisp(y, des); fit <- glmQLFit(y, des, robust = TRUE); qlf <- glmQLFTest(fit, coef = 2)
et <- topTags(qlf, n = Inf, sort.by = "none")$table
# limma-voom
v <- voom(y, des); lf <- eBayes(lmFit(v, des), robust = TRUE); lt <- topTable(lf, coef = 2, n = Inf, sort.by = "none")
saveRDS(list(v = v, design = des), file.path(od, "voom_object_CD11b.rds"))   # own object, for camera/fry/roast

# sensitivity: carry-over and library-quality covariates (3 residual df: interpret cautiously)
sc <- run_deseq(~ carryover + treatment)$res
su <- run_deseq(~ pct_unmapped + treatment)$res
# leave-one-out
loo <- sapply(S, function(s) {
  k <- setdiff(S, s); r <- run_deseq(~ treatment, data = cd[k, , drop = FALSE], counts = cntk[, k])$res
  r$log2FoldChange
})
loo_p <- sapply(S, function(s) {
  k <- setdiff(S, s); r <- run_deseq(~ treatment, data = cd[k, , drop = FALSE], counts = cntk[, k])$res
  r$padj
})

intr <- read.delim(file.path(repo, "sorted_glia_55ZS67/tables/CD11b_microglia_intrinsic_genes.tsv"))
a <- ann[match(rownames(res), ann$gene_id), ]
out <- data.frame(gene_id = rownames(res), gene_name = a$gene_name, gene_biotype = a$gene_biotype,
                  baseMean = res$baseMean, log2FC = res$log2FoldChange, lfcSE = res$lfcSE,
                  CI95_low = res$log2FoldChange - 1.96 * res$lfcSE, CI95_high = res$log2FoldChange + 1.96 * res$lfcSE,
                  log2FC_shrunk_normal = shr$log2FoldChange, stat = res$stat, pvalue = res$pvalue, padj = res$padj,
                  edgeR_logFC = et$logFC, edgeR_F = et$F, edgeR_PValue = et$PValue, edgeR_FDR = et$FDR,
                  limma_logFC = lt$logFC, limma_t = lt$t, limma_P = lt$P.Value, limma_adjP = lt$adj.P.Val,
                  carryadj_log2FC = sc$log2FoldChange, carryadj_padj = sc$padj,
                  unmappedadj_log2FC = su$log2FoldChange, unmappedadj_padj = su$padj,
                  loo_log2FC_min = apply(loo, 1, min), loo_log2FC_max = apply(loo, 1, max),
                  loo_sign_consistent = apply(sign(loo) == sign(res$log2FoldChange), 1, all),
                  loo_n_padj05 = rowSums(loo_p < 0.05, na.rm = TRUE),
                  microglia_intrinsic = intr$microglia_intrinsic[match(rownames(res), intr$gene_id)],
                  carryover_reason = intr$reason_excluded[match(rownames(res), intr$gene_id)])
out <- cbind(out, setNames(as.data.frame(nc), paste0("norm_", S)))
out$direction <- ifelse(is.na(out$padj) | out$padj >= 0.05, "ns", ifelse(out$log2FC > 0, "up_in_Spp1siRNA", "down_in_Spp1siRNA"))
out <- out[order(out$pvalue), ]
write.table(out, file.path(od, "complete_differential_expression.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
rk <- out[!is.na(out$stat), c("gene_id", "gene_name", "stat", "log2FC", "padj")]; rk <- rk[order(-rk$stat), ]
write.table(rk, file.path(od, "ranked_genes_DESeq2_Wald_stat.rnk.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(subset(out, direction == "up_in_Spp1siRNA")[, 1:12], file.path(od, "upregulated_FDR05.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(subset(out, direction == "down_in_Spp1siRNA")[, 1:12], file.path(od, "downregulated_FDR05.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

cat("DESeq2 padj<0.05:", sum(out$padj < 0.05, na.rm = TRUE), " up:", sum(out$direction == "up_in_Spp1siRNA"), " down:", sum(out$direction == "down_in_Spp1siRNA"), "\n")
cat("padj<0.1:", sum(out$padj < 0.1, na.rm = TRUE), "\n")
cat("edgeR FDR<0.05:", sum(out$edgeR_FDR < 0.05), " limma adjP<0.05:", sum(out$limma_adjP < 0.05), "\n")
cat("carry-adj padj<0.05:", sum(out$carryadj_padj < 0.05, na.rm = TRUE), " unmapped-adj padj<0.05:", sum(out$unmappedadj_padj < 0.05, na.rm = TRUE), "\n")
cat("Spearman DESeq2 stat vs edgeR sign(logFC)*sqrt(F):", cor(out$stat, sign(out$edgeR_logFC) * sqrt(out$edgeR_F), method = "spearman", use = "c"),
    " vs limma t:", cor(out$stat, out$limma_t, method = "spearman", use = "c"), "\n")
print(head(out[, c("gene_name", "baseMean", "log2FC", "padj", "edgeR_FDR", "limma_adjP", "carryadj_padj", "loo_n_padj05", "microglia_intrinsic")], 40))
writeLines(capture.output(sessionInfo()), file.path(root, "logs/sessionInfo_R_03.txt"))
