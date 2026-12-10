# Apply the frozen checker v2 §6 selection rule (decision D16) to the 20 mouse runs.
# Written before any 1e5-permutation run existed.
#
# Inputs: <runs_dir> containing <SECTION>_r<RADIUS>_<real|scrambled>.rds from cytosignal_radius_run.R
# Slot: "diffusion-Raw_smooth" (the radius affects only diffusion-dependent pairs, v2 §1).
#
# Recovery for pair p, section s, radius r (v2 §6):
#   log2 odds ratio of being significant (spatial FDR < 0.05, res.list$result) in expected receiver cells
#   vs all other cells after QC, Haldane +0.5; scored 0 if the pair has < 50 significant cells or was not tested.
#   R(r) = median over 4 pairs x 2 sections.
# Negative constraint: in the scrambled run of each section, (high-quality interactions / interactions tested) <= 0.05.
#   Contact pairs are reported separately and do not enter the constraint (they do not depend on the radius).
# Choice: among radii meeting the constraint in both sections, the largest R(r); within 0.25 log2 of the
#   best, the smallest radius. Stop if no radius meets the constraint, or if R(r) <= 0 for all radii.
#
# Usage: Rscript score_radius_tuning.R <runs_dir> <out_dir>
# (RADIUS_SCORER_SELFTEST=1 relaxes the radius/permutation checks; for testing the code on smoke runs only)
a <- commandArgs(trailingOnly = TRUE); rd <- a[1]; od <- a[2]; dir.create(od, showWarnings = FALSE, recursive = TRUE)
slot <- "diffusion-Raw_smooth"
controls <- list(CSF1__CSF1R = c("microglia", "BAM"), IL34__CSF1R = c("microglia", "BAM"),
                 PDGFB__PDGFRB = "mural", VEGFC__KDR = "endothelial")
sections <- c("WTM", "WTF"); radii <- c(15, 30, 50, 100, 200)
rec <- list(); neg <- list()
for (s in sections) for (r in radii) {
  fr <- file.path(rd, sprintf("%s_r%d_real.rds", s, r)); fs <- file.path(rd, sprintf("%s_r%d_scrambled.rds", s, r))
  if (!file.exists(fr) || !file.exists(fs)) stop("missing run: ", s, " r", r)
  R <- readRDS(fr); S <- readRDS(fs)
  stopifnot(Sys.getenv("RADIUS_SCORER_SELFTEST") == "1" || (R$radius == r && S$radius == r), R$coords == "real", S$coords == "scrambled", (R$perm.size == 1e5 && S$perm.size == 1e5) || Sys.getenv("RADIUS_SCORER_SELFTEST") == "1")
  cells <- R$cells_after_qc; ct <- as.character(R$clusters[cells])
  for (p in names(controls)) {
    sig <- R$slots[[slot]]$result[[p]]; tested <- p %in% R$slots[[slot]]$tested
    isr <- ct %in% controls[[p]]; iss <- cells %in% sig
    n11 <- sum(isr & iss); n10 <- sum(isr & !iss); n01 <- sum(!isr & iss); n00 <- sum(!isr & !iss)
    lor <- log2(((n11 + .5) * (n00 + .5)) / ((n10 + .5) * (n01 + .5)))
    score <- if (!tested || length(sig) < 50) 0 else lor
    rec[[length(rec) + 1]] <- data.frame(section = s, radius = r, pair = p, tested = tested, n_sig = length(sig),
      sig_in_receivers = n11, receivers = n11 + n10, log2OR = lor, recovery = score)
  }
  for (sl in c("diffusion-Raw_smooth", "contact-Raw_smooth")) {
    for (cs in list(list("real", R), list("scrambled", S))) {
      x <- cs[[2]]$slots[[sl]]
      neg[[length(neg) + 1]] <- data.frame(section = s, radius = r, slot = sl, coords = cs[[1]],
        tested = length(x$tested), hq = length(x$result.hq), frac_hq = length(x$result.hq) / length(x$tested))
    }
  }
}
rec <- do.call(rbind, rec); neg <- do.call(rbind, neg)
Rr <- aggregate(recovery ~ radius, rec, median); names(Rr)[2] <- "R"
ok <- aggregate(frac_hq ~ radius, neg[neg$slot == "diffusion-Raw_smooth" & neg$coords == "scrambled", ], max)
Rr$scrambled_max_frac <- ok$frac_hq[match(Rr$radius, ok$radius)]
Rr$meets_constraint <- Rr$scrambled_max_frac <= 0.05
el <- subset(Rr, meets_constraint)
verdict <- if (nrow(el) == 0) {
  "STOP: no radius meets the scrambled-section constraint (v2 §6: fix the pipeline, not the threshold)."
} else if (all(Rr$R <= 0)) {
  "STOP: R(r) <= 0 at every radius; positive controls not recovered (v2 §6)."
} else {
  best <- max(el$R); cand <- el$radius[el$R >= best - 0.25]
  sprintf("CHOSEN radius = %d um (best eligible R = %.3f; radii within 0.25 log2: %s)", min(cand), best, paste(cand, collapse = ", "))
}
write.csv(rec, file.path(od, "radius_recovery_per_pair.csv"), row.names = FALSE)
write.csv(neg, file.path(od, "radius_negative_control.csv"), row.names = FALSE)
write.csv(Rr, file.path(od, "radius_selection.csv"), row.names = FALSE)
writeLines(c("# G2 radius selection (checker v2 §6)", "", verdict, "", capture.output(print(Rr, row.names = FALSE))),
           file.path(od, "radius_selection.md"))
cat(verdict, "\n"); print(Rr, row.names = FALSE)
