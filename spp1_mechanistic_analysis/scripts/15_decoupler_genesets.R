# (a) PROGENy restricted to microglia-intrinsic genes (carry-over control)
# (b) decoupleR multi-method + consensus on the frozen H1-H9 gene sets, both fractions.
suppressMessages({library(progeny); library(decoupleR); library(dplyr); library(tidyr)})
set.seed(20261201)
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
root <- dirname(here)
od <- file.path(root, "results/pathway_activity")

data(model_mouse_full, package = "progeny")
model_mouse_full$pathway <- as.character(model_mouse_full$pathway)
model_mouse_full$gene <- as.character(model_mouse_full$gene)
pnet <- model_mouse_full %>% group_by(pathway) %>% slice_min(p.value, n = 500) %>% ungroup() %>%
  dplyr::select(source = pathway, target = gene, mor = weight) %>%
  distinct(source, target, .keep_all = TRUE) %>% mutate(likelihood = 1)

de <- read.delim(file.path(root, "results/differential_expression/complete_differential_expression.tsv"))
de <- de[!is.na(de$stat) & !is.na(de$gene_name) & de$gene_name != "", ]
de <- de[!duplicated(de$gene_name), ]
intr <- de[as.character(de$microglia_intrinsic) == "True", ]
mk <- function(d) matrix(d$stat, ncol = 1, dimnames = list(d$gene_name, "Spp1_vs_NTC"))

cmp <- lapply(list(all = de, intrinsic = intr), function(d)
  run_mlm(mat = mk(d), network = pnet, minsize = 20) %>% dplyr::select(source, score, p_value))
P <- merge(cmp$all, cmp$intrinsic, by = "source", suffixes = c("_allgenes", "_intrinsic"))
P$padj_allgenes <- p.adjust(P$p_value_allgenes, "BH"); P$padj_intrinsic <- p.adjust(P$p_value_intrinsic, "BH")
P <- P[order(P$p_value_allgenes), ]
write.table(P, file.path(od, "progeny_CD11b_allgenes_vs_intrinsic.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("=== PROGENy, CD11b: all tested genes vs microglia-intrinsic genes only\n")
print(format(P, digits = 3))

# ---- (b) decoupleR on the frozen gene sets
long <- read.delim(file.path(root, "gene_sets/hypothesis_gene_sets_long.tsv"))
long <- long[long$ensembl_gene_id != "" & !is.na(long$ensembl_gene_id), ]
KEY <- c("H3a_cholesterol_biosynthesis_enzymes","TF_SREBF2_targets","H2_lysosomal_proteolysis",
         "H2_V_ATPase_acidification","H2_TFEB_TFE3_CLEAR_targets","ST_DAM_brief_noSpp1",
         "H7_lipoprotein_secretion_APOE","H6_oxysterol_enzymes","ST_homeostatic_brief",
         "H6_ISG_footprint","H5_inflammasome_assembly_pyroptosis","ST_glucocorticoid_stress")
gnet <- long[long$module %in% KEY, c("module", "gene_symbol_mouse")]
names(gnet) <- c("source", "target")
gnet <- distinct(gnet); gnet$mor <- 1; gnet$likelihood <- 1
gnet$source <- as.character(gnet$source); gnet$target <- as.character(gnet$target)

one <- function(tag, de_file) {
  d <- read.delim(file.path(root, "results/differential_expression", de_file))
  d <- d[!is.na(d$stat) & !is.na(d$gene_name) & d$gene_name != "", ]; d <- d[!duplicated(d$gene_name), ]
  m <- mk(d)
  meth <- list(ulm = run_ulm, wmean = run_wmean, wsum = run_wsum, ora = function(mat, network, minsize)
    run_ora(mat = mat, network = network, minsize = minsize, n_up = 300, n_bottom = 300))
  acts <- bind_rows(lapply(names(meth), function(x) {
    r <- tryCatch(meth[[x]](mat = m, network = gnet, minsize = 3), error = function(e) NULL)
    if (is.null(r)) return(NULL)
    r$method <- x; r
  }))
  cons <- tryCatch(run_consensus(acts), error = function(e) NULL)
  w <- acts %>% filter(statistic %in% c("ulm","norm_wmean","norm_wsum","ora")) %>%
    dplyr::select(statistic, source, p_value) %>% pivot_wider(names_from = statistic, values_from = p_value)
  if (!is.null(cons)) w <- merge(w, cons %>% dplyr::select(source, consensus_score = score, consensus_p = p_value), by = "source")
  w$fraction <- tag; w
}
G <- bind_rows(one("CD11b", "complete_differential_expression.tsv"),
               one("ACSA2", "complete_differential_expression_ACSA2.tsv"))
write.table(G, file.path(od, "decoupler_multimethod_frozen_sets.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("\n=== decoupleR multi-method p-values on the frozen gene sets (gene-level methods; consensus combines them)\n")
for (f in c("CD11b","ACSA2")) { cat("\n--", f, "\n"); print(format(G[G$fraction == f, ], digits = 3), row.names = FALSE) }
writeLines(capture.output(sessionInfo()), file.path(root, "logs/sessionInfo_R_15.txt"))
