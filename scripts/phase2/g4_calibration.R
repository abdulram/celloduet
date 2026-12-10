# Gate G4 calibration (checker v1 §3 and G4 "donor-structure check").
#
# Mode "nullsplit" (§3 FPR 1): units from Not AD + Low discovery donors only; donors are
#   randomly split into two pseudo-groups (balanced); the pseudo-group is the tested term.
# Mode "cpsperm" (G4 donor-structure check): all discovery units with local CPS; the
#   donor -> CPS mapping is permuted ACROSS DONORS (each donor receives another donor's
#   region-matched local Aβ and pTau CPS, jointly); both CPS terms are tested.
# Model (frozen G4): voomWithDreamWeights + dream,
#   ~ test_term(s) + region + age + sex + PMI + apoe4 + batch [+ local CPS in nullsplit] + (1|donor),
#   minus fixed-effect columns aliased with earlier ones (estimable(), F19)
#   test terms and continuous covariates standardised so logFC is per SD.
# Recorded per iteration: genes tested, n nominal p < 0.05, n passing the frozen threshold
#   (FDR < 0.05 and |logFC per SD| >= 0.2), minimum p. Nothing about the unpermuted disease
#   covariates is ever fitted as a test term or written out (guard below).
# Pre-stated targets: nullsplit: fraction of iterations with >= 1 gene passing <= 0.05
#   (under the global null, BH FDR control = family-wise control), and mean per-gene
#   nominal rate ~0.05; cpsperm: per-gene nominal p < 0.05 rate <= 0.06.
#
# Usage: Rscript g4_calibration.R <pb_dir> <mode> <first_iter> <n_iter> <out.csv> [cores] [Satterthwaite|Kenward-Roger]
suppressPackageStartupMessages({ library(Matrix); library(edgeR); library(variancePartition); library(BiocParallel) })
a <- commandArgs(trailingOnly = TRUE)
pb <- a[1]; mode <- a[2]; first <- as.integer(a[3]); nit <- as.integer(a[4]); outf <- a[5]
cores <- if (length(a) >= 6) as.integer(a[6]) else 1L
ddf <- if (length(a) >= 7) a[7] else "Satterthwaite"   # small-sample df for dream (F20)
stopifnot(ddf %in% c("Satterthwaite", "Kenward-Roger"))
stopifnot(mode %in% c("nullsplit", "cpsperm"))
param <- if (cores > 1) MulticoreParam(cores) else SerialParam()

Y <- readMM(file.path(pb, "pvm_pb_counts.mtx"))
U <- read.csv(file.path(pb, "pvm_pb_units.csv"), stringsAsFactors = FALSE)
U$pass_min10 <- as.logical(U$pass_min10)  # pandas writes True/False; R reads them as character
rownames(Y) <- make.unique(read.csv(file.path(pb, "genes.csv"))$gene_symbol); colnames(Y) <- U$unit
keep <- U$pass_min10 & !is.na(U$CPS_Local_ABeta) & !is.na(U$PMI)
if (mode == "nullsplit") keep <- keep & U$adnc %in% c("Not AD", "Low")
U <- U[keep, ]; Y <- Y[, keep]
z <- function(x) (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
U$age_z <- z(U$age); U$pmi_z <- z(U$PMI); U$region <- factor(U$region); U$batch <- factor(U$batch)
U$sex <- factor(U$sex); U$donor <- factor(U$donor_label)
dge <- DGEList(as.matrix(Y)); dge <- dge[filterByExpr(dge, group = NULL), , keep.lib.sizes = FALSE]
dge <- calcNormFactors(dge)
donors <- levels(U$donor)
cat(sprintf("mode %s: units %d, donors %d, genes tested %d\n", mode, ncol(dge), length(donors), nrow(dge)))

# F3 unit test: random effect is the donor, and tested terms are constant within donor (nullsplit)
stopifnot(all(table(U$donor) >= 1), nlevels(U$donor) == length(unique(U$donor_label)))


# Aliased-covariate rule (pipeline fix, decision log F19): build the fixed-effect design in the
# frozen order (tested terms first, then region, age, sex, PMI, APOE4, batch, CPS), drop any column
# that is a linear combination of earlier ones (QR with no pivoting beyond rank), never a tested term.
# In SEA-AD Multiregion the 10x chemistry is nested in region except in MTG, and the null pool has
# no APOE4 carriers, so those columns can be unestimable. Dropped columns are written to the output.
estimable <- function(fixed, tests, d) {
  X <- model.matrix(fixed, model.frame(fixed, d, na.action = na.fail))
  stopifnot(nrow(X) == nrow(d))
  keepc <- c()
  for (j in seq_len(ncol(X))) {
    cand <- c(keepc, j)
    if (qr(X[, cand, drop = FALSE])$rank == length(cand)) keepc <- cand
  }
  dropped <- setdiff(colnames(X), colnames(X)[keepc])
  stopifnot(!any(tests %in% dropped))
  X <- X[, keepc, drop = FALSE]
  colnames(X) <- make.names(colnames(X)); stopifnot(all(tests %in% colnames(X)))
  list(X = X, dropped = dropped)
}

thr <- function(tt) sum(tt$adj.P.Val < 0.05 & abs(tt$logFC) >= 0.2)
res <- list()
for (it in first:(first + nit - 1)) {
  set.seed(100000 + it)
  if (mode == "nullsplit") {
    g <- setNames(sample(rep(0:1, length.out = length(donors))), donors)
    U$pseudo <- z(g[as.character(U$donor)])
    stopifnot(all(tapply(U$pseudo, U$donor, function(v) length(unique(v))) == 1))
    U$ab_z <- z(U$CPS_Local_ABeta); U$tau_z <- z(U$CPS_Local_pTau)
    fixed <- ~ pseudo + region + age_z + sex + pmi_z + apoe4 + batch + ab_z + tau_z
    tests <- "pseudo"
  } else {
    repeat { p <- setNames(sample(donors), donors); if (any(p != donors)) break }   # guard: never identity
    stopifnot(sum(p == donors) < length(donors))
    cps <- read.csv(file.path(pb, "pvm_pb_units.csv"))[, c("donor_label", "region", "CPS_Local_ABeta", "CPS_Local_pTau")]
    key <- paste(p[as.character(U$donor)], U$region)
    m <- match(key, paste(cps$donor_label, cps$region))
    U$ab_z <- z(cps$CPS_Local_ABeta[m]); U$tau_z <- z(cps$CPS_Local_pTau[m])
    ok <- !is.na(U$ab_z) & !is.na(U$tau_z)   # the source donor may lack this region or its CPS: drop those units
    fixed <- ~ ab_z + tau_z + region + age_z + sex + pmi_z + apoe4 + batch
    tests <- c("ab_z", "tau_z")
  }
  sel <- if (mode == "cpsperm") ok else rep(TRUE, nrow(U))
  Ud <- droplevels(U[sel, ])
  E <- estimable(fixed, tests, Ud)
  Ud <- cbind(Ud[, c("donor"), drop = FALSE], as.data.frame(E$X)); rownames(Ud) <- colnames(dge)[sel]
  form <- as.formula(paste("~ 0 +", paste(colnames(E$X), collapse = " + "), "+ (1 | donor)"))
  v <- voomWithDreamWeights(dge[, sel], form, Ud, BPPARAM = param)
  fit <- eBayes(dream(v, form, Ud, ddf = ddf, BPPARAM = param))
  for (te in tests) {
    tt <- topTable(fit, coef = te, number = Inf, sort.by = "none")
    res[[length(res) + 1]] <- data.frame(mode = mode, iter = it, term = te, units = ncol(v),
      genes = nrow(tt), n_nominal = sum(tt$P.Value < 0.05), n_pass = thr(tt), min_p = min(tt$P.Value), ddf = ddf,
      dropped = paste(E$dropped, collapse = ";"))
  }
  cat(sprintf("iter %d done\n", it))
}
write.csv(do.call(rbind, res), outf, row.names = FALSE)
writeLines(capture.output(sessionInfo()), sub("\\.csv$", "_sessionInfo.txt", outf))
