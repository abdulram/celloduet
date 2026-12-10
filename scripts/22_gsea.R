#!/usr/bin/env Rscript
# Phase 4.1: rank-based GSEA (fgsea multilevel) on moderated t, per cell type + interaction; both-region models (primary) and hippocampus.
# Gene sets: msigdbr (MSigDB 2026.1.Hs) Hallmark, Reactome, GO:BP, KEGG_MEDICUS, WikiPathways; size 15-500 within each tested universe.
# BH FDR within each (model x collection). Ambient-prone genes are kept in the ranking (flagged in leading edges).
suppressMessages({library(fgsea); library(msigdbr); library(data.table)})
set.seed(42)
root <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), ".."))
tab <- file.path(root, "results/tables"); out <- file.path(tab, "gsea"); dir.create(out, showWarnings = FALSE)
cols <- list(HALLMARK = list("H", NULL), REACTOME = list("C2", "CP:REACTOME"), GOBP = list("C5", "GO:BP"),
             KEGG = list("C2", "CP:KEGG_MEDICUS"), WIKIPATHWAYS = list("C2", "CP:WIKIPATHWAYS"))
gs <- lapply(cols, function(x) { m <- msigdbr(species = "Homo sapiens", collection = x[[1]], subcollection = x[[2]]); split(m$gene_symbol, m$gs_name) })
db <- unique(msigdbr(species = "Homo sapiens", collection = "H")$db_version)
amb <- fread(file.path(root, "data/processed/pseudobulk/ambient_prone_genes.tsv"))$Gene
res <- list()
for (sfx in c("_bothregions", "")) for (k in c("microglia", "BAM", "interaction")) {
  d <- fread(file.path(tab, paste0("DE_", k, sfx, ".tsv"))); st <- setNames(d$t, d$gene); st <- st[!duplicated(names(st))]
  for (cn in names(gs)) {
    r <- fgsea(gs[[cn]], st, minSize = 15, maxSize = 500, eps = 0)
    if (!nrow(r)) next
    r[, `:=`(model = paste0(k, ifelse(sfx == "", "_hippocampus", sfx)), collection = cn, universe = length(st))]
    r[, leadingEdge_ambient := sapply(leadingEdge, function(x) paste(intersect(x, amb), collapse = ","))]
    r[, leadingEdge := sapply(leadingEdge, paste, collapse = ",")]
    res[[length(res) + 1]] <- r
  }
}
R <- rbindlist(res); setorder(R, model, collection, pval)
fwrite(R, file.path(out, "gsea_all.tsv"), sep = "\t")
writeLines(c(paste("MSigDB", db), capture.output(sessionInfo())), file.path(out, "sessionInfo.txt"))
print(R[, .(n_sets = .N, n_FDR0.1 = sum(padj < 0.1), n_FDR0.05 = sum(padj < 0.05)), by = .(model, collection)])
