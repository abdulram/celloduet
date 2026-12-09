# Compare our CytoSignal run on D1 with the authors' deposited object.
# Both inputs are compact summaries written by extract_cs_summary.R.
#
# Pre-stated reproduction criteria (written before any comparison was run):
#   R1  identical post-QC location set and gene set; identical r.diffuse.scale / sigma.scale
#   R2  Spp1-Cd44 per-location LRscore: Spearman rho >= 0.99 (deterministic step;
#       expected to be identical up to floating point)
#   R3  Spp1-Cd44 significant locations (result list): Jaccard >= 0.90
#       (permutation null depends on the RNG stream, so exact equality is not required)
#   R4  all interactions: per-interaction count of significant locations,
#       Spearman rho >= 0.90; high-quality interaction sets Jaccard >= 0.90
#
# Usage: Rscript compare_d1_reproduction.R <ours_summary.rds> <authors_summary.rds> <out_dir>
suppressPackageStartupMessages(library(Matrix))
args <- commandArgs(trailingOnly = TRUE)
ours <- readRDS(args[1]); auth <- readRDS(args[2]); out.dir <- args[3]
dir.create(out.dir, showWarnings = FALSE, recursive = TRUE)
rep <- character(); say <- function(...) { m <- paste0(...); cat(m, "\n"); rep <<- c(rep, m) }
jac <- function(a, b) if (length(union(a, b)) == 0) NA else length(intersect(a, b)) / length(union(a, b))
sigcells <- function(x) if (is.null(x)) character(0) else if (is.character(x)) x else names(x)

say("# D1 reproduction: ours (CytoSignal ", ours$version, ") vs authors' deposited object (", auth$version, ")")
say("## R1 inputs and parameters")
say("locations: ours ", length(ours$cells), ", authors ", length(auth$cells), ", identical set: ",
    setequal(ours$cells, auth$cells))
say("genes: ours ", length(ours$genes), ", authors ", length(auth$genes), ", identical set: ",
    setequal(ours$genes, auth$genes))
say("r.diffuse.scale ours ", ours$parameters$r.diffuse.scale, " / authors ", auth$parameters$r.diffuse.scale,
    "; sigma.scale ours ", signif(ours$parameters$sigma.scale, 6), " / authors ", signif(auth$parameters$sigma.scale, 6))

ii <- auth$inter.index
nm <- function(id) paste0(ii[id, "partner_a"], "-", ii[id, "partner_b"])
rows <- list()
for (s in names(auth$slots)) {
  A <- auth$slots[[s]]; O <- ours$slots[[s]]
  cells <- intersect(rownames(A$score), rownames(O$score))
  ids <- intersect(colnames(A$score), colnames(O$score))
  say("## slot ", s, ": interactions ours ", ncol(O$score), ", authors ", ncol(A$score), ", shared ", length(ids))
  for (id in ids) {
    a <- A$score[cells, id]; o <- O$score[cells, id]
    rho <- suppressWarnings(cor(a, o, method = "spearman"))
    sa <- sigcells(A$result[[id]]); so <- sigcells(O$result[[id]])
    rows[[length(rows) + 1]] <- data.frame(slot = s, intr = id, name = nm(id),
      score_spearman = rho, score_maxabsdiff = max(abs(a - o)),
      nsig_authors = length(sa), nsig_ours = length(so), sig_jaccard = jac(sa, so),
      hq_authors = id %in% names(A$result.hq), hq_ours = id %in% names(O$result.hq))
  }
  say("high-quality interaction sets: authors ", length(A$result.hq), ", ours ", length(O$result.hq),
      ", Jaccard ", round(jac(names(A$result.hq), names(O$result.hq)), 4))
}
tab <- do.call(rbind, rows)
write.csv(tab, file.path(out.dir, "d1_reproduction_per_interaction.csv"), row.names = FALSE)

say("## R2/R3 Spp1-Cd44")
spp <- tab[grepl("SPP1|Spp1|OSTP", tab$name) & grepl("CD44", toupper(tab$name)), ]
if (nrow(spp) == 0) say("Spp1-Cd44 not found by name; see inter.index") else
  for (i in seq_len(nrow(spp))) say(spp$slot[i], " ", spp$intr[i], " (", spp$name[i], "): score rho ",
    signif(spp$score_spearman[i], 6), ", max|diff| ", signif(spp$score_maxabsdiff[i], 3),
    "; significant locations authors ", spp$nsig_authors[i], " / ours ", spp$nsig_ours[i],
    ", Jaccard ", round(spp$sig_jaccard[i], 4))

say("## R4 all interactions")
for (s in unique(tab$slot)) {
  t <- tab[tab$slot == s, ]
  say(s, ": median score rho ", signif(median(t$score_spearman, na.rm = TRUE), 6),
      " (min ", signif(min(t$score_spearman, na.rm = TRUE), 4), "); n-significant Spearman ",
      round(cor(t$nsig_authors, t$nsig_ours, method = "spearman"), 4),
      "; median significant-set Jaccard ", round(median(t$sig_jaccard, na.rm = TRUE), 4))
}
writeLines(rep, file.path(out.dir, "d1_reproduction_report.md"))
