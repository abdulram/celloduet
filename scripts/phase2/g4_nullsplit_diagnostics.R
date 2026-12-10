# Diagnose the G4 null-split failure (decision log F20). Same 14-donor pool and the same
# seeds as g4_calibration.R nullsplit (set.seed(100000 + iter)), so the pseudo-groups match.
# Compares, for a donor-level test term:
#   A  dream (Satterthwaite) + eBayes          -- the current pipeline
#   B  dream (Satterthwaite), no eBayes
#   C  limma voom + duplicateCorrelation(block = donor), consensus within-donor correlation
#   D  donor-level limma: sum counts per donor across regions, voom, ~ pseudo + covariates
#      (region composition per donor enters as the fraction of nuclei from each region class)
# Fixed effects as in the frozen model, minus aliased columns (estimable(), F19).
# Usage: Rscript g4_nullsplit_diagnostics.R <pb_dir> <first_iter> <n_iter> <out.csv> [cores] [methods, e.g. ABCD or D]
suppressPackageStartupMessages({ library(Matrix); library(edgeR); library(variancePartition); library(BiocParallel) })
a <- commandArgs(trailingOnly = TRUE)
pb <- a[1]; first <- as.integer(a[2]); nit <- as.integer(a[3]); outf <- a[4]
methods <- if (length(a) >= 6) strsplit(a[6], "")[[1]] else c("A", "B", "C", "D")
param <- if (length(a) >= 5 && as.integer(a[5]) > 1) MulticoreParam(as.integer(a[5])) else SerialParam()
Y <- readMM(file.path(pb, "pvm_pb_counts.mtx")); U <- read.csv(file.path(pb, "pvm_pb_units.csv"), stringsAsFactors = FALSE)
U$pass_min10 <- as.logical(U$pass_min10)
rownames(Y) <- make.unique(read.csv(file.path(pb, "genes.csv"))$gene_symbol); colnames(Y) <- U$unit
keep <- U$pass_min10 & !is.na(U$CPS_Local_ABeta) & !is.na(U$PMI) & U$adnc %in% c("Not AD", "Low")
U <- U[keep, ]; Y <- Y[, keep]; rownames(U) <- U$unit
z <- function(x) (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
U$age_z <- z(U$age); U$pmi_z <- z(U$PMI); U$ab_z <- z(U$CPS_Local_ABeta); U$tau_z <- z(U$CPS_Local_pTau)
U$region <- factor(U$region); U$batch <- factor(U$batch); U$sex <- factor(U$sex); U$donor <- factor(U$donor_label)
dge <- DGEList(as.matrix(Y)); dge <- calcNormFactors(dge[filterByExpr(dge, group = NULL), , keep.lib.sizes = FALSE])
donors <- levels(U$donor)
estX <- function(fixed, d) {
  X <- model.matrix(fixed, model.frame(fixed, d, na.action = na.fail)); k <- c()
  for (j in seq_len(ncol(X))) if (qr(X[, c(k, j), drop = FALSE])$rank == length(k) + 1) k <- c(k, j)
  X <- X[, k, drop = FALSE]; colnames(X) <- make.names(colnames(X)); X
}
# donor-level data for D
D <- U[!duplicated(U$donor_label), c("donor_label", "age_z", "sex", "pmi_z")]; rownames(D) <- D$donor_label
YD <- sapply(D$donor_label, function(d) rowSums(as.matrix(Y[, U$donor_label == d, drop = FALSE])))
D$frac_multiome <- sapply(D$donor_label, function(d) mean(U$batch[U$donor_label == d] == "10xMultiome;GEX"))
dgeD <- DGEList(YD); dgeD <- calcNormFactors(dgeD[filterByExpr(dgeD, group = NULL), , keep.lib.sizes = FALSE])
cat(sprintf("units %d, donors %d, genes (unit) %d, genes (donor) %d\n", ncol(dge), length(donors), nrow(dge), nrow(dgeD)))

summ <- function(meth, it, tt) data.frame(method = meth, iter = it, genes = nrow(tt),
  n_nominal = sum(tt$P.Value < 0.05), n_pass = sum(tt$adj.P.Val < 0.05 & abs(tt$logFC) >= 0.2), min_p = min(tt$P.Value))
res <- list()
for (it in first:(first + nit - 1)) {
  set.seed(100000 + it)
  g <- setNames(sample(rep(0:1, length.out = length(donors))), donors)
  U$pseudo <- z(g[as.character(U$donor)])
  if (any(c("A", "B", "C") %in% methods)) {
  X <- estX(~ pseudo + region + age_z + sex + pmi_z + apoe4 + batch + ab_z + tau_z, U)
  Ud <- cbind(U[, "donor", drop = FALSE], as.data.frame(X))
  form <- as.formula(paste("~ 0 +", paste(colnames(X), collapse = " + "), "+ (1 | donor)"))
  v <- voomWithDreamWeights(dge, form, Ud, BPPARAM = param)
  f <- dream(v, form, Ud, BPPARAM = param)
  res[[length(res) + 1]] <- summ("A_dream_eBayes", it, topTable(eBayes(f), coef = "pseudo", number = Inf, sort.by = "none"))
  res[[length(res) + 1]] <- summ("B_dream_raw", it, topTable(f, coef = "pseudo", number = Inf, sort.by = "none"))
  # C: voom + duplicateCorrelation (two rounds, as in the limma user guide)
  vC <- voom(dge, X); dc <- duplicateCorrelation(vC, X, block = U$donor)
  vC <- voom(dge, X, block = U$donor, correlation = dc$consensus.correlation)
  dc <- duplicateCorrelation(vC, X, block = U$donor)
  fC <- eBayes(lmFit(vC, X, block = U$donor, correlation = dc$consensus.correlation))
  r <- summ("C_voom_dupcor", it, topTable(fC, coef = "pseudo", number = Inf, sort.by = "none")); r$consensus_rho <- dc$consensus.correlation
  res[[length(res) + 1]] <- r
  }
  # D: donor-level pseudobulk
  D$pseudo <- z(g[D$donor_label])
  XD <- estX(~ pseudo + age_z + sex + pmi_z + frac_multiome, D)
  fD <- eBayes(lmFit(voom(dgeD, XD), XD))
  res[[length(res) + 1]] <- summ("D_donor_level", it, topTable(fD, coef = "pseudo", number = Inf, sort.by = "none"))
  cat(sprintf("iter %d done\n", it))
}
out <- do.call(rbind, lapply(res, function(r) { if (is.null(r$consensus_rho)) r$consensus_rho <- NA; r }))
write.csv(out, outf, row.names = FALSE)
writeLines(capture.output(sessionInfo()), sub("\\.csv$", "_sessionInfo.txt", outf))
