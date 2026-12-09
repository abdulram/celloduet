# Summarise G4 calibration outputs against the pre-stated targets (see g4_calibration.R).
# Usage: Rscript summarise_g4_calibration.R <dir_with_csvs>
d <- commandArgs(trailingOnly = TRUE)[1]
x <- do.call(rbind, lapply(list.files(d, "^(nullsplit|cpsperm)_.*\\.csv$", full.names = TRUE), read.csv))
x <- x[!duplicated(x[, c("mode", "iter", "term")]), ]
for (m in unique(x$mode)) for (te in unique(x$term[x$mode == m])) {
  s <- x[x$mode == m & x$term == te, ]
  rate <- sum(s$n_nominal) / sum(s$genes)
  fw <- mean(s$n_pass > 0)
  cat(sprintf("%s / %s: iterations %d; units %s; genes %s\n", m, te, nrow(s),
              paste(range(s$units), collapse = "-"), paste(range(s$genes), collapse = "-")))
  cat(sprintf("  per-gene nominal p<0.05 rate %.4f (per-iteration median %.4f, 95th pct %.4f)\n",
              rate, median(s$n_nominal / s$genes), quantile(s$n_nominal / s$genes, 0.95)))
  cat(sprintf("  iterations with >=1 gene at FDR<0.05 & |logFC/SD|>=0.2: %.3f (n=%d)\n", fw, sum(s$n_pass > 0)))
  if (m == "nullsplit") cat(sprintf("  TARGET family-wise <= 0.05: %s\n", ifelse(fw <= 0.05, "PASS", "FAIL")))
  if (m == "cpsperm") cat(sprintf("  TARGET nominal rate <= 0.06: %s\n", ifelse(rate <= 0.06, "PASS", "FAIL")))
}
