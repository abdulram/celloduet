#!/usr/bin/env Rscript
# Phase 7c: Hallmark + curated-signature fgsea on SEA-AD DE (base and agonal covsets), same settings as 22_gsea.R / 26_signatures.R.
suppressMessages({library(fgsea); library(msigdbr); library(data.table)})
set.seed(42)
root <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), ".."))
tab <- file.path(root, "results/tables")
m <- msigdbr(species = "Homo sapiens", collection = "H"); sets <- split(m$gene_symbol, m$gs_name)
S <- fread(file.path(root, "resources/signatures/signatures_long.tsv"))[species == "human" & !grepl("top50|_text$", signature)]
sets <- c(sets, split(S$gene, S$signature))
R <- rbindlist(lapply(Sys.glob(file.path(tab, "seaad", "*", "DE_*.tsv")), function(f) {
  d <- fread(f); st <- setNames(d$t, d$gene); st <- st[!duplicated(names(st)) & is.finite(st)]
  r <- fgsea(sets, st, minSize = 10, maxSize = 500, eps = 0)
  r[, `:=`(covset = basename(dirname(f)), model = sub("^DE_", "", sub("\\.tsv$", "", basename(f))), leadingEdge = NULL)]
}))
R[, family := ifelse(grepl("^HALLMARK", pathway), "HALLMARK", "signatures")]
R[, padj := p.adjust(pval, "BH"), by = .(covset, model, family)]
fwrite(R, file.path(tab, "07_seaad_gsea.tsv"), sep = "\t")
sel <- c("HALLMARK_HYPOXIA", "HALLMARK_TNFA_SIGNALING_VIA_NFKB", "HALLMARK_MTORC1_SIGNALING", "HALLMARK_INTERFERON_GAMMA_RESPONSE", "Sun2023_MG0_markers", "Sun2023_MG4_markers", "Sun2023_MG7_markers", "Sun2023_MG2_markers", "Sun2023_MG10_markers", "HAM_up_Srinivasan2020")
x <- R[pathway %in% sel]; x[, v := sprintf("%.2f%s", NES, ifelse(padj < 0.1, "*", ""))]
print(dcast(x[covset == "base"], pathway ~ model, value.var = "v")); print(dcast(x[covset == "agonal"], pathway ~ model, value.var = "v"))
