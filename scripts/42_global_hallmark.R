#!/usr/bin/env Rscript
# Phase 5c / confound check: Hallmark fgsea on AD vs NCI moderated t for every cell type (non-myeloid from 41_de_global.R,
# myeloid from DE_*_bothregions / hippocampus). If stress programs (hypoxia, TNFa-NFkB, UPR, mTORC1) are AD-down in all cell types,
# the myeloid signal is more likely a donor-level (agonal/tissue) effect than a myeloid-specific AD response.
suppressMessages({library(fgsea); library(msigdbr); library(data.table)})
set.seed(42)
root <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), ".."))
tab <- file.path(root, "results/tables")
m <- msigdbr(species = "Homo sapiens", collection = "H"); H <- split(m$gene_symbol, m$gs_name)
fl <- c(Sys.glob(file.path(tab, "de_global/DE_*.tsv")),
        setNames(file.path(tab, c("DE_microglia_bothregions.tsv", "DE_BAM_bothregions.tsv", "DE_microglia.tsv", "DE_BAM.tsv")), NULL))
lab <- function(f) { b <- sub("^DE_", "", sub("\\.tsv$", "", basename(f))); if (!grepl("_(hippocampus|bothregions)$", b)) b <- paste0(b, "_hippocampus"); b }
R <- rbindlist(lapply(fl, function(f) {
  d <- fread(f); st <- setNames(d$t, d$gene); st <- st[!duplicated(names(st))]
  r <- fgsea(H, st, minSize = 15, maxSize = 500, eps = 0); b <- lab(f)
  r[, `:=`(celltype = sub("_(hippocampus|bothregions)$", "", b), model = sub(".*_", "", b), leadingEdge = NULL)]
}))
fwrite(R, file.path(tab, "05_hallmark_all_celltypes.tsv"), sep = "\t")
sel <- c("HALLMARK_HYPOXIA", "HALLMARK_TNFA_SIGNALING_VIA_NFKB", "HALLMARK_UNFOLDED_PROTEIN_RESPONSE", "HALLMARK_MTORC1_SIGNALING", "HALLMARK_GLYCOLYSIS", "HALLMARK_INFLAMMATORY_RESPONSE", "HALLMARK_INTERFERON_GAMMA_RESPONSE")
x <- dcast(R[pathway %in% sel & model == "bothregions"], pathway ~ celltype, value.var = "NES"); print(x, digits = 2)
x <- dcast(R[pathway %in% sel & model == "bothregions"], pathway ~ celltype, value.var = "padj"); print(x, digits = 2)
