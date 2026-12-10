#!/usr/bin/env Rscript
# Phase 4.3: curated signatures (data/raw/signatures/signatures_long.tsv; every list sourced from the original supplement,
# provenance in data/raw/signatures/PROVENANCE.md). Mouse genes mapped 1:1 to human via MGI HOM_MouseHumanSequence.rpt
# (one-to-one orthologues only). Text-only example lists (*_text) excluded. fgsea on moderated t of each DE model;
# minSize 5 within universe; BH within model across signatures. Also reports overlap of each signature with Phase 3 classes.
suppressMessages({library(fgsea); library(data.table)})
set.seed(42)
root <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), ".."))
tab <- file.path(root, "results/tables"); out <- file.path(tab, "signatures"); dir.create(out, showWarnings = FALSE)
S <- fread(file.path(root, "data/raw/signatures/signatures_long.tsv"))[!grepl("_text$", signature)]
H <- fread(file.path(root, "data/raw/orthology/HOM_MouseHumanSequence.rpt"))
setnames(H, c("DB Class Key", "Common Organism Name"), c("key", "org"))
m <- H[org == "mouse, laboratory", .(key, mouse = Symbol)]; h <- H[org == "human", .(key, human = Symbol)]
o <- merge(m, h, by = "key"); o <- o[, if (.N == 1) .SD, by = key][, if (.N == 1) .SD, by = mouse]
S[, human := fifelse(species == "human", gene, o$human[match(gene, o$mouse)])]
map <- S[, .(n_source = .N, n_mapped = sum(!is.na(human))), by = .(signature, species)]
S <- unique(S[!is.na(human), .(signature, human)])
sets <- split(S$human, S$signature)
cls <- fread(file.path(tab, "03_gene_classes.tsv"))[, .(gene, class)]
amb <- fread(file.path(root, "data/processed/pseudobulk/ambient_prone_genes.tsv"))$Gene
res <- list()
for (sfx in c("_bothregions", "")) for (k in c("microglia", "BAM", "interaction")) {
  d <- fread(file.path(tab, paste0("DE_", k, sfx, ".tsv"))); st <- setNames(d$t, d$gene); st <- st[!duplicated(names(st))]
  r <- fgsea(sets, st, minSize = 5, maxSize = 2000, eps = 0)
  r[, `:=`(model = paste0(k, ifelse(sfx == "", "_hippocampus", sfx)), universe = length(st))]
  r[, leadingEdge_ambient := sapply(leadingEdge, function(x) paste(intersect(x, amb), collapse = ","))]
  r[, leadingEdge := sapply(leadingEdge, paste, collapse = ",")]
  res[[length(res) + 1]] <- r
}
R <- rbindlist(res); setorder(R, model, pval)
R <- merge(R, map, by.x = "pathway", by.y = "signature", all.x = TRUE)
fwrite(R[order(model, pval)], file.path(out, "signature_gsea.tsv"), sep = "\t")
ov <- merge(S, cls, by.x = "human", by.y = "gene")[class != "unchanged", .(genes = paste(sort(human), collapse = ","), n = .N), by = .(signature, class)]
fwrite(ov[order(signature, class)], file.path(out, "signature_class_overlap.tsv"), sep = "\t")
fwrite(map, file.path(out, "signature_mapping.tsv"), sep = "\t")
print(map)
print(R[padj < 0.1 | grepl("HAM|tier|nearest", pathway), .(model, pathway, size, NES = round(NES, 2), pval = signif(pval, 2), padj = signif(padj, 2))][order(pathway, model)])
print(ov)
