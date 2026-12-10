#!/usr/bin/env Rscript
# Sensitivity: Hallmark + curated-signature fgsea on the stress-adjusted myeloid models (11_de.R covset 'stress'),
# compared with the base models. Output results/tables/05_stress_adjusted_gsea.tsv
suppressMessages({library(fgsea); library(msigdbr); library(data.table)})
set.seed(42)
root <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), ".."))
tab <- file.path(root, "results/tables")
m <- msigdbr(species = "Homo sapiens", collection = "H"); sets <- split(m$gene_symbol, m$gs_name)
S <- fread(file.path(root, "resources/signatures/signatures_long.tsv"))[signature %like% "^Sun2023|^HAM"]
sets <- c(sets, split(S$gene, S$signature))
R <- rbindlist(lapply(c("base", "stress"), function(cv) rbindlist(lapply(c("microglia", "BAM", "interaction"), function(k) {
  d <- fread(file.path(tab, "de", paste0("decontX_", cv, "_min10_mc5"), paste0("DE_", k, "_bothregions.tsv")))
  tcol <- intersect(c("t", "T"), names(d))[1]; st <- setNames(d[[tcol]], d[[1]]); st <- st[!duplicated(names(st))]
  r <- fgsea(sets, st, minSize = 5, maxSize = 500, eps = 0); r[, `:=`(covset = cv, model = k, leadingEdge = NULL)]
}))))
fwrite(R, file.path(tab, "05_stress_adjusted_gsea.tsv"), sep = "\t")
sel <- c("HALLMARK_HYPOXIA", "HALLMARK_TNFA_SIGNALING_VIA_NFKB", "HALLMARK_MTORC1_SIGNALING", "HALLMARK_INTERFERON_GAMMA_RESPONSE", "HALLMARK_INFLAMMATORY_RESPONSE",
         "Sun2023_MG0_markers", "Sun2023_MG4_markers", "Sun2023_MG2_markers", "Sun2023_MG5_markers", "Sun2023_MG6_markers", "Sun2023_MG7_markers", "Sun2023_MG10_markers", "HAM_up_Srinivasan2020")
x <- R[pathway %in% sel]; x[, v := sprintf("%.2f%s", NES, ifelse(padj < 0.1, "*", ""))]
print(dcast(x, pathway ~ model + covset, value.var = "v"))
