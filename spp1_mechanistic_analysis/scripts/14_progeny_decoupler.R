# Off-the-shelf pathway/TF activity inference: PROGENy (published mouse model) + decoupleR (multi-method consensus).
# Replaces the hand-curated "footprint" sets used earlier. Both sorted fractions.
suppressMessages({library(progeny); library(decoupleR); library(dplyr); library(tidyr)})
set.seed(20261201)
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
root <- dirname(here)
od <- file.path(root, "results/pathway_activity"); dir.create(od, FALSE, TRUE)

# ---- PROGENy mouse network (top 500 responsive genes per pathway, the package default for human/mouse full model)
data(model_mouse_full, package = "progeny")
# NOTE: progeny ships pathway/gene as FACTORS; decoupleR indexes mor_mat[[target, source]], which
# silently uses factor level codes and errors. Coerce to character.
model_mouse_full$pathway <- as.character(model_mouse_full$pathway)
model_mouse_full$gene    <- as.character(model_mouse_full$gene)
net <- model_mouse_full %>% group_by(pathway) %>% slice_min(p.value, n = 500) %>% ungroup() %>%
  dplyr::select(source = pathway, target = gene, mor = weight) %>%
  distinct(source, target, .keep_all = TRUE) %>% mutate(likelihood = 1)
cat("PROGENy net:", length(unique(net$source)), "pathways,", nrow(net), "edges\n")

run_fraction <- function(tag, de_file, vst_file, samples) {
  de <- read.delim(file.path(root, "results/differential_expression", de_file))
  de <- de[!is.na(de$stat) & !is.na(de$gene_name) & de$gene_name != "", ]
  de <- de[!duplicated(de$gene_name), ]
  mat <- matrix(de$stat, ncol = 1, dimnames = list(de$gene_name, "Spp1_vs_NTC"))

  # ---------- contrast-level activity, several decoupleR methods
  methods <- list(mlm = run_mlm, ulm = run_ulm, wsum = run_wsum, wmean = run_wmean)
  acts <- bind_rows(lapply(names(methods), function(m) {
    r <- methods[[m]](mat = mat, network = net, minsize = 20)
    r$method <- m; r
  }))
  cons <- run_consensus(acts)                      # decoupleR's own consensus across methods
  out <- acts %>% filter(statistic %in% c("mlm","ulm","wsum","norm_wsum","wmean","norm_wmean")) %>%
    dplyr::select(statistic, source, score, p_value) %>%
    bind_rows(cons %>% dplyr::select(statistic, source, score, p_value)) %>%
    mutate(fraction = tag)
  write.table(out, file.path(od, paste0("progeny_decoupler_contrast_", tag, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)

  # ---------- per-sample pathway activity (the standard PROGENy use: scaled activity per sample)
  v <- read.delim(file.path(root, "results/differential_expression", vst_file), row.names = 1)
  colnames(v) <- sub("^X", "", colnames(v))
  v <- v[, samples, drop = FALSE]
  sym <- de$gene_name[match(rownames(v), de$gene_id)]
  keep <- !is.na(sym) & !duplicated(sym)
  vm <- as.matrix(v[keep, ]); rownames(vm) <- sym[keep]
  ps <- run_mlm(mat = vm, network = net, minsize = 20)
  psw <- ps %>% filter(statistic == "mlm") %>% dplyr::select(source, condition, score) %>%
    pivot_wider(names_from = condition, values_from = score)
  grp <- rep(c("NTC","Spp1"), each = 3)
  # exact permutation over all 10 unique 3v3 splits (the only valid test at n=3v3)
  combs <- combn(6, 3); combs <- combs[, apply(combs, 2, function(x) 1 %in% x), drop = FALSE]
  res <- lapply(seq_len(nrow(psw)), function(i) {
    x <- as.numeric(psw[i, samples])
    obs <- abs(mean(x[4:6]) - mean(x[1:3]))
    nulls <- apply(combs, 2, function(s) abs(mean(x[s]) - mean(x[-s])))
    data.frame(pathway = psw$source[[i]], NTC_mean = mean(x[1:3]), Spp1_mean = mean(x[4:6]),
               diff = mean(x[4:6]) - mean(x[1:3]), perm_p = mean(nulls >= obs - 1e-12),
               t_p = tryCatch(t.test(x[4:6], x[1:3])$p.value, error = function(e) NA))
  })
  res <- bind_rows(res); res$fraction <- tag
  res <- cbind(res, setNames(as.data.frame(psw[, samples]), paste0("act_", samples)))
  write.table(res, file.path(od, paste0("progeny_per_sample_", tag, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
  list(contrast = out, persample = res)
}

A <- run_fraction("CD11b", "complete_differential_expression.tsv", "vst_CD11b.tsv", paste0("55ZS67_", 1:6))
B <- run_fraction("ACSA2", "complete_differential_expression_ACSA2.tsv", "vst_ACSA2.tsv", paste0("55ZS67_", 7:12))

fmt <- function(x, tag) {
  w <- x$contrast %>% filter(statistic %in% c("mlm","consensus")) %>%
    dplyr::select(statistic, source, score, p_value) %>%
    pivot_wider(names_from = statistic, values_from = c(score, p_value))
  p <- x$persample %>% dplyr::select(source = pathway, diff, perm_p)
  m <- merge(w, p, by = "source")
  m$padj_mlm <- p.adjust(m$p_value_mlm, "BH")
  m[order(m$p_value_mlm), c("source","score_mlm","p_value_mlm","padj_mlm","score_consensus","p_value_consensus","diff","perm_p")]
}
cat("\n================ PROGENy pathway activity, CD11b+ microglia (positive = higher in Spp1 siRNA)\n")
print(format(fmt(A), digits = 3))
cat("\n================ PROGENy pathway activity, ACSA-2+ (control fraction)\n")
print(format(fmt(B), digits = 3))
writeLines(capture.output(sessionInfo()), file.path(root, "logs/sessionInfo_R_14.txt"))
