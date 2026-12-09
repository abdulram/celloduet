#!/usr/bin/env Rscript
# Phase 0.3 — Does CytoSignal's bundled LR database cover BAM-relevant ligands/receptors?
# Compares (a) pairs CytoSignal actually scores, (b) the full CellPhoneDB v2 index shipped
# with CytoSignal, and (c) CellPhoneDB v5 (ventolab/cellphonedb-data) for the same genes.
# Usage: Rscript scripts/phase0/lr_db_coverage.R <cytosignal_repo_dir> <cellphonedb_data_dir> <outdir>
# Pinned commits used for the logged run:
#   welch-lab/CytoSignal       b2c1a3cfda258fa57f6c8c3a92635dfe4b0505a0 (v0.5.1)
#   ventolab/cellphonedb-data  71ffa8a163389913907d40993bec2821a111f64d
args <- commandArgs(TRUE); cs <- args[1]; cp <- args[2]; out <- args[3]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
e <- new.env()
for (f in c("db.diff", "db.cont", "g_to_u", "inter.index")) load(file.path(cs, "data", paste0(f, ".rda")), envir = e)
u2g <- setNames(e$g_to_u$gene_name, e$g_to_u$uniprot)

# (a) pairs CytoSignal scores, long format
rows <- list()
for (db in c("db.diff", "db.cont")) for (role in c("ligands", "receptors")) {
  x <- get(db, e)[[role]]
  rows[[paste(db, role)]] <- data.frame(mode = ifelse(db == "db.diff", "diffusible", "contact"),
                                        role = sub("s$", "", role), interaction = as.character(x),
                                        uniprot = names(x), gene = u2g[names(x)])
}
used <- do.call(rbind, rows)
write.csv(used, file.path(out, "cytosignal_scored_pairs_long.csv"), row.names = FALSE)

ii <- e$inter.index
ii$scored_by_cytosignal <- ii$id_cp_interaction %in% used$interaction
cat("CellPhoneDB v2 interactions in CytoSignal index:", nrow(ii), "\n")
cat("Scored by CytoSignal:", sum(ii$scored_by_cytosignal), "\n")
cat("Dropped, by recep_flag (0 = no partner annotated receptor, 2 = both receptors):\n")
print(table(recep_flag = ii$recep_flag[!ii$scored_by_cytosignal]))

# (c) CellPhoneDB v5
I <- read.csv(file.path(cp, "data", "interaction_input.csv"))
G <- read.csv(file.path(cp, "data", "gene_input.csv"))
C <- read.csv(file.path(cp, "data", "complex_input.csv"))
v5u2g <- setNames(G$hgnc_symbol, G$uniprot)
cx <- function(nm) { r <- C[C$complex_name == nm, paste0("uniprot_", 1:4)]
  if (!nrow(r)) return(NA_character_); u <- unlist(r[1, ]); u <- u[!is.na(u) & u != ""]; paste(v5u2g[u], collapse = "+") }
pname <- function(p) ifelse(p %in% names(v5u2g), v5u2g[p], vapply(p, cx, ""))
I$a <- pname(I$partner_a); I$b <- pname(I$partner_b)

genes <- c(
  # SPP1 axis (researcher priority)
  "SPP1","CD44","ITGAV","ITGB1","ITGB3","ITGB5","ITGA4","ITGA5","ITGA8","ITGA9","PTGER4",
  # BAM maintenance / identity
  "CSF1","IL34","CSF1R","LYVE1","MRC1","CD163","SIGLEC1",
  # AD genetics / lipid / phagocytosis
  "APOE","TREM2","TYROBP","CLU","APP","LRP1","GAS6","PROS1","MERTK","AXL","CD36",
  # complement
  "C1QA","C3","C3AR1","ITGAM","ITGB2","C5AR1",
  # antigen presentation / T cells
  "CD74","MIF","HLA-DRA","HLA-DRB1","CD4","CXCL16","CXCR6","CXCL10","CXCR3",
  # vascular / mural / fibroblast
  "PDGFB","PDGFRB","VEGFA","KDR","FLT1","ANGPT2","TEK","TGFB1","TGFBR2","CXCL12","CXCR4","ICAM1","VCAM1","FN1","COL4A1",
  # microglia-checkpoint pairs
  "CX3CL1","CX3CR1","CD200","CD200R1","CD47","SIRPA","CCL2","CCR2","IL1B","IL1R1","TNF","IGF1","IGF1R","IL10")
lab_used <- function(id) { s <- used[used$interaction == id, ]
  sprintf("%s->%s[%s]", paste(unique(s$gene[s$role == "ligand"]), collapse = "+"),
          paste(unique(s$gene[s$role == "receptor"]), collapse = "+"), s$mode[1]) }
res <- do.call(rbind, lapply(genes, function(g) {
  ids <- unique(used$interaction[which(used$gene == g)])
  m5 <- I[grepl(paste0("(^|\\+)", g, "($|\\+)"), I$a) | grepl(paste0("(^|\\+)", g, "($|\\+)"), I$b), ]
  data.frame(gene = g, n_scored_cytosignal = length(ids),
             scored_pairs = paste(vapply(ids, lab_used, ""), collapse = "; "),
             n_cellphonedb_v5 = nrow(m5), v5_pairs = paste(paste(m5$a, m5$b, sep = "-"), collapse = "; "))
}))
write.csv(res, file.path(out, "bam_gene_lr_coverage.csv"), row.names = FALSE)
print(res[, c("gene", "n_scored_cytosignal", "n_cellphonedb_v5")], row.names = FALSE)
sessionInfo()
