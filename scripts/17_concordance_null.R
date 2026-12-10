#!/usr/bin/env Rscript
# Phase 3a: (1) permutation null for the BAM-vs-microglia logFC correlation: diagnosis labels are shuffled across donors
# (same permutation for both cell types and both regions), both per-cell-type models refit (both-region model, donor block with the
# observed consensus correlation held fixed for speed); (2) RRHO2 on signed -log10 P (threshold-free concordance).
suppressMessages({library(edgeR); library(limma); library(data.table); library(RRHO2)})
set.seed(1)
root <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), ".."))
pbdir <- file.path(root, "data/processed/pseudobulk"); tab <- file.path(root, "results/tables"); fig <- file.path(root, "results/figures")
nperm <- as.integer(Sys.getenv("NPERM", "500"))
pb <- as.matrix(data.frame(fread(file.path(pbdir, "pb_decontX.tsv.gz")), row.names = 1, check.names = FALSE))
cd <- data.frame(fread(file.path(pbdir, "pb_coldata.tsv"))); cd <- cd[cd$n_nuclei >= 10, ]
cd$sex <- factor(cd$sex); cd$age_z <- as.numeric(scale(cd$age)); cd$region <- factor(cd$region)
mg <- fread(file.path(tab, "DE_microglia_bothregions.tsv")); bam <- fread(file.path(tab, "DE_BAM_bothregions.tsv"))
genes <- intersect(mg$gene, bam$gene)
prep <- function(ct) {
  s <- cd[cd$celltype == ct, ]; y <- DGEList(pb[, s$sample]); keep <- filterByExpr(y, group = s$diagnosis, min.count = 5)
  y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE]); list(s = s, y = y)
}
P <- list(microglia = prep("microglia"), BAM = prep("BAM"))
fitct <- function(p, dx, rho = NULL) {
  s <- p$s; s$diagnosis <- factor(dx[s$donor], levels = c("NCI", "AD"))
  X <- model.matrix(~ diagnosis + sex + age_z + region, s)
  if (is.null(rho)) {
    v <- voomWithQualityWeights(p$y, X); rho <- duplicateCorrelation(v, X, block = s$donor)$consensus
  }
  v <- voomWithQualityWeights(p$y, X, block = s$donor, correlation = rho)
  f <- eBayes(lmFit(v, X, block = s$donor, correlation = rho))
  list(t = f$t[, "diagnosisAD"], lfc = f$coefficients[, "diagnosisAD"], se = f$stdev.unscaled[, "diagnosisAD"] * sqrt(f$s2.post), rho = rho)
}
don <- unique(cd[, c("donor", "diagnosis")]); dx0 <- setNames(don$diagnosis, don$donor)
o <- lapply(P, fitct, dx = dx0); rhos <- sapply(o, `[[`, "rho")
stat <- function(o) {
  a <- o$microglia; b <- o$BAM; g <- intersect(intersect(names(a$lfc), names(b$lfc)), genes)
  w <- 1 / (a$se[g]^2 + b$se[g]^2)
  c(spearman_lfc = cor(a$lfc[g], b$lfc[g], method = "spearman"), spearman_t = cor(a$t[g], b$t[g], method = "spearman"),
    weighted_pearson_lfc = cov.wt(cbind(a$lfc[g], b$lfc[g]), wt = w / sum(w), cor = TRUE)$cor[1, 2])
}
obs <- stat(o)
perm <- t(sapply(seq_len(nperm), function(i) {
  dx <- setNames(sample(dx0), names(dx0)); stat(list(microglia = fitct(P$microglia, dx, rhos["microglia"]), BAM = fitct(P$BAM, dx, rhos["BAM"])))
}))
res <- data.frame(statistic = names(obs), observed = obs, null_mean = colMeans(perm), null_sd = apply(perm, 2, sd),
  null_q95 = apply(perm, 2, quantile, 0.95), perm_p_one_sided = (colSums(perm >= rep(obs, each = nrow(perm))) + 1) / (nperm + 1),
  n_perm = nperm, n_genes = length(genes))
fwrite(res, file.path(tab, "03_global_concordance.tsv"), sep = "\t"); fwrite(data.table(perm), file.path(tab, "03_global_concordance_null_draws.tsv.gz"), sep = "\t")
print(res)
# RRHO2 on signed -log10(P) of the observed primary tables
sc <- function(d) setNames(-log10(d$P) * sign(d$logFC), d$gene)
a <- sc(mg)[genes]; b <- sc(bam)[genes]
L1 <- data.frame(gene = genes, value = a); L2 <- data.frame(gene = genes, value = b)
r <- RRHO2_initialize(L1, L2, labels = c("Microglia AD vs NCI", "BAM AD vs NCI"), log10.ind = TRUE, method = "hyper", stepsize = 10)
for (ext in c("pdf", "png")) {
  if (ext == "pdf") pdf(file.path(fig, "03_RRHO2.pdf"), 7, 6) else png(file.path(fig, "03_RRHO2.png"), 1400, 1200, res = 200)
  RRHO2_heatmap(r); dev.off()
}
fwrite(data.table(r$hypermat, keep.rownames = TRUE), file.path(tab, "03_RRHO2_hypermat.tsv.gz"), sep = "\t")
q <- list(uu = r$genelist_uu$gene_list_overlap_uu, dd = r$genelist_dd$gene_list_overlap_dd, ud = r$genelist_ud$gene_list_overlap_ud, du = r$genelist_du$gene_list_overlap_du)
fwrite(rbindlist(lapply(names(q), function(k) data.table(quadrant = k, gene = q[[k]])), fill = TRUE), file.path(tab, "03_RRHO2_quadrant_genes.tsv"), sep = "\t")
cat("RRHO2 quadrant overlap sizes:", paste(names(q), lengths(q), collapse = " "), "\n")
