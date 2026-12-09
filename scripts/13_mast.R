#!/usr/bin/env Rscript
# Phase 2c (b): nucleus-level MAST, reproducing the paper's AD DE settings (sensitivity analysis only):
# zlm ~ diagnosis + cngeneson + age + sex + batch; LRT on diagnosis; |ln FC| > 0.3; Bonferroni P < 0.01.
# Batch = inferred library prefix (see notes/decisions.md). NOT donor-aware: nucleus-level p-values are anti-conservative.
suppressMessages({library(MAST); library(Matrix); library(data.table)})
set.seed(0); options(mc.cores = 4)
root <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), ".."))
inp <- file.path(root, "data/processed/mast_in"); out <- file.path(root, "results/tables/de/mast_paper"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
for (ct in c("microglia", "BAM")) {
  X <- as.matrix(readMM(file.path(inp, paste0(ct, "_log2cpm.mtx"))))
  rownames(X) <- readLines(file.path(inp, paste0(ct, "_genes.tsv")))
  cells <- data.frame(fread(file.path(inp, paste0(ct, "_cells.tsv"))), row.names = 1); colnames(X) <- rownames(cells)
  cells$diagnosis <- factor(cells$diagnosis, levels = c("NCI", "AD")); cells$cngeneson <- as.numeric(scale(cells$cngeneson))
  cells$age <- as.numeric(scale(cells$age)); cells$batch <- factor(cells$batch_prefix)
  sca <- FromMatrix(X, cData = cells, fData = data.frame(primerid = rownames(X)), check_sanity = FALSE)
  z <- zlm(~ diagnosis + cngeneson + age + sex + batch, sca, method = "bayesglm", ebayes = TRUE)
  s <- summary(z, doLRT = "diagnosisAD")$datatable
  p <- s[contrast == "diagnosisAD" & component == "H", .(gene = primerid, P = `Pr(>Chisq)`)]
  lfc <- s[contrast == "diagnosisAD" & component == "logFC", .(gene = primerid, log2FC = coef, ci.hi, ci.lo)]
  r <- merge(p, lfc, by = "gene"); r[, lnFC := log2FC * log(2)]; r[, P_bonf := pmin(1, P * .N)]; r[, FDR := p.adjust(P, "BH")]
  r[, paper_sig := abs(lnFC) > 0.3 & P_bonf < 0.01]; setorder(r, P)
  fwrite(r, file.path(out, paste0("MAST_", ct, "_hippocampus.tsv")), sep = "\t")
  cat(ct, ncol(X), "nuclei,", nrow(X), "genes, paper-threshold DEGs:", sum(r$paper_sig, na.rm = TRUE), "\n")
}
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
