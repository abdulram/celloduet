# Sample-level competitive (camera, inter-gene correlation estimated) and self-contained (fry, roast) tests,
# plus GSVA per-sample scores, for frozen hypothesis modules and global collections. limma-voom on the CD11b design.
suppressMessages({library(limma); library(edgeR); library(GSVA)})
set.seed(20261201)
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
root <- dirname(here)
vo <- readRDS(file.path(root, "results/differential_expression/voom_object_CD11b.rds")); v <- vo$v; des <- vo$design
de <- read.delim(file.path(root, "results/differential_expression/complete_differential_expression.tsv"))
intr <- de$gene_id[which(as.character(de$microglia_intrinsic) == "True")]
sl <- read.delim(file.path(root, "gene_sets/hypothesis_gene_sets.tsv"))
long <- read.delim(file.path(root, "gene_sets/hypothesis_gene_sets_long.tsv"))
long <- long[long$ensembl_gene_id != "", ]
hs <- split(long$ensembl_gene_id, factor(long$module, levels = unique(long$module)))
read_gmt <- function(f) { l <- strsplit(readLines(f), "\t"); setNames(lapply(l, function(x) x[-(1:2)]), sapply(l, `[`, 1)) }

test_sets <- function(sets, vv, minsize = 3, tag = "") {
  idx <- ids2indices(sets, rownames(vv)); idx <- idx[lengths(idx) >= minsize]
  cam <- camera(vv, idx, des, contrast = 2, inter.gene.cor = NA, sort = FALSE)       # estimated correlation
  cam01 <- camera(vv, idx, des, contrast = 2, inter.gene.cor = 0.01, sort = FALSE)
  fr <- fry(vv, idx, des, contrast = 2, sort = "none")
  data.frame(module = names(idx), n_tested = lengths(idx),
             camera_direction = cam$Direction, camera_p = cam$PValue, camera_igc_est_p = cam$PValue,
             camera_cor01_p = cam01$PValue, fry_direction = fr$Direction, fry_p = fr$PValue, fry_p_mixed = fr$PValue.Mixed,
             row.names = NULL)
}
hres <- list()
for (u in c("all", "intrinsic")) {
  vv <- if (u == "all") v else v[rownames(v) %in% intr, ]
  r <- test_sets(hs, vv); r$universe <- u
  idx <- ids2indices(hs, rownames(vv)); idx <- idx[lengths(idx) >= 3]
  ro <- roast(vv, idx, des, contrast = 2, nrot = 9999, set.statistic = "mean")
  ro <- ro[match(r$module, rownames(ro)), ]
  r$roast_direction <- ro$Direction; r$roast_p <- ro$PValue; r$roast_p_mixed <- ro$PValue.Mixed
  r$roast_prop_up <- ro$PropUp; r$roast_prop_down <- ro$PropDown
  hres[[u]] <- r
}
H <- do.call(rbind, hres)
H$family <- sl$hypothesis[match(H$module, sl$module)]
H$family_group <- ifelse(H$family %in% c(paste0("H", 1:9), "AMY"), "HYPOTHESIS_H1-H9+AMY", H$family)
for (col in c("camera_p", "fry_p", "fry_p_mixed", "roast_p")) {
  H[[sub("_p", "_FDR_family", col)]] <- ave(H[[col]], H$family_group, H$universe, FUN = function(p) p.adjust(p, "BH"))
}
write.table(H, file.path(root, "results/hypothesis_enrichment/camera_fry_roast_hypothesis_modules.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# per-sample scores: GSVA and mean z-score (intrinsic genes only for z-score)
E <- v$E
gp <- gsvaParam(E, hs, minSize = 3, kcdf = "Gaussian")
gs <- gsva(gp, verbose = FALSE)
z <- t(scale(t(E)))
zs <- t(sapply(names(hs), function(m) { g <- intersect(hs[[m]], intersect(rownames(z), intr)); if (length(g) < 2) rep(NA, ncol(z)) else colMeans(z[g, , drop = FALSE]) }))
colnames(zs) <- colnames(E)
write.table(data.frame(module = rownames(gs), gs), file.path(root, "results/hypothesis_enrichment/gsva_scores_per_sample.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(data.frame(module = rownames(zs), zs), file.path(root, "results/hypothesis_enrichment/module_zscore_intrinsic_per_sample.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# global collections: camera (estimated inter-gene correlation), all-gene universe
gdir <- file.path(root, "gene_sets/global")
G <- list(GO_BP = "GO_BP_mouse_ensembl.gmt", GO_MF = "GO_MF_mouse_ensembl.gmt", GO_CC = "GO_CC_mouse_ensembl.gmt",
          Hallmark_v7.0 = "Hallmark_v7.0_mouse_ensembl.gmt", WikiPathways_mouse = "WikiPathways_mouse_ensembl.gmt")
gr <- do.call(rbind, lapply(names(G), function(k) {
  s <- read_gmt(file.path(gdir, G[[k]])); idx <- ids2indices(s, rownames(v)); idx <- idx[lengths(idx) >= 15]
  cam <- camera(v, idx, des, contrast = 2, inter.gene.cor = NA, sort = FALSE)
  data.frame(database = k, pathway = rownames(cam), camera_n = cam$NGenes, camera_direction = cam$Direction, camera_p = cam$PValue,
             camera_FDR = p.adjust(cam$PValue, "BH"), row.names = NULL)
}))
write.table(gr, file.path(root, "results/global_enrichment/camera_global_collections.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("global camera FDR<0.05 by db:\n"); print(tapply(gr$camera_FDR < 0.05, gr$database, sum))
cat("hypothesis family camera FDR<0.05 (all/intrinsic):\n"); print(table(H$universe[H$camera_FDR_family < 0.05], H$family_group[H$camera_FDR_family < 0.05]))
writeLines(capture.output(sessionInfo()), file.path(root, "logs/sessionInfo_R_06.txt"))
