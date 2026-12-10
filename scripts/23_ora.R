#!/usr/bin/env Rscript
# Phase 4.2: over-representation per gene class (03_gene_classes.tsv, both-region classes).
# Background = all 918 genes tested in BOTH cell types (the class universe). Ambient-prone genes are excluded
# from the foreground (class column already routes them to 'ambient_prone'), but stay in the background.
# Collections: GO:BP via clusterProfiler::enrichGO (org.Hs.eg.db), and Hallmark/Reactome via enricher (MSigDB, same as 22_gsea.R).
# Size limits 10-500 genes within the universe; BH within (class x collection). GO terms simplified (Wang, cutoff 0.7).
suppressMessages({library(clusterProfiler); library(org.Hs.eg.db); library(msigdbr); library(data.table)})
root <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), ".."))
tab <- file.path(root, "results/tables"); out <- file.path(tab, "ora"); dir.create(out, showWarnings = FALSE)
cl <- fread(file.path(tab, "03_gene_classes.tsv")); univ <- unique(cl$gene)
fg <- list(concordant_up = cl[class == "concordant_up", gene], concordant_down = cl[class == "concordant_down", gene],
           concordant_any = cl[class %in% c("concordant_up", "concordant_down"), gene],
           BAM_specific_or_interaction = cl[class %in% c("BAM_specific", "interaction_other"), gene])
t2g <- rbindlist(lapply(list(HALLMARK = c("H", ""), REACTOME = c("C2", "CP:REACTOME")), function(x) {
  m <- if (x[2] == "") msigdbr(species = "Homo sapiens", collection = x[1]) else msigdbr(species = "Homo sapiens", collection = x[1], subcollection = x[2])
  data.table(term = m$gs_name, gene = m$gene_symbol) }), idcol = "collection")
res <- list()
for (k in names(fg)) {
  g <- fg[[k]]; cat(k, length(g), "genes\n")
  go <- enrichGO(g, OrgDb = org.Hs.eg.db, keyType = "SYMBOL", ont = "BP", universe = univ, minGSSize = 10, maxGSSize = 500,
                 pvalueCutoff = 1, qvalueCutoff = 1, pAdjustMethod = "BH")
  if (!is.null(go) && nrow(as.data.frame(go))) {
    d <- as.data.table(as.data.frame(go)); d[, `:=`(collection = "GOBP", simplified_kept = ID %in% tryCatch(
      as.data.frame(simplify(go, cutoff = 0.7, by = "p.adjust", measure = "Wang"))$ID, error = function(e) ID))]
    res[[length(res) + 1]] <- d[, class := k]
  }
  for (cn in unique(t2g$collection)) {
    e <- enricher(g, TERM2GENE = t2g[collection == cn, .(term, gene)], universe = univ, minGSSize = 10, maxGSSize = 500,
                  pvalueCutoff = 1, qvalueCutoff = 1, pAdjustMethod = "BH")
    if (!is.null(e) && nrow(as.data.frame(e))) res[[length(res) + 1]] <- as.data.table(as.data.frame(e))[, `:=`(collection = cn, simplified_kept = NA, class = k)]
  }
}
R <- rbindlist(res, fill = TRUE); setorder(R, class, collection, pvalue)
fwrite(R[, .(class, collection, ID, Description, GeneRatio, BgRatio, pvalue, p.adjust, qvalue, Count, geneID, simplified_kept)],
       file.path(out, "ora_all.tsv"), sep = "\t")
writeLines(c(paste("universe", length(univ)), capture.output(sessionInfo())), file.path(out, "sessionInfo.txt"))
print(R[, .(n_terms = .N, n_FDR0.1 = sum(p.adjust < 0.1), min_p = signif(min(pvalue), 3)), by = .(class, collection)])
print(R[p.adjust < 0.25, .(class, collection, Description = substr(Description, 1, 60), Count, pvalue = signif(pvalue, 2), p.adjust = signif(p.adjust, 2))][1:40])
