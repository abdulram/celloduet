#!/usr/bin/env Rscript
# Phase 1c (b): DecontX (celda) per library, z = global Leiden clusters. Writes decontaminated counts
# (rounded) for myeloid-subset nuclei only, plus per-nucleus contamination estimates for all nuclei.
suppressMessages({library(celda); library(Matrix)})
set.seed(0)
root <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), ".."))
inp <- file.path(root, "data/processed/decontx_in"); out <- file.path(root, "data/processed/decontx_out")
dir.create(out, showWarnings = FALSE)
genes <- readLines(file.path(inp, "genes.tsv"))
keep_cells <- readLines(file.path(root, "data/processed/myeloid_cell_ids.txt"))
libs <- sub("\\.mtx$", "", list.files(inp, pattern = "\\.mtx$"))
if (length(commandArgs(TRUE)) > 0) libs <- intersect(libs, commandArgs(TRUE))  # run selected libraries (parallel driver)
for (g in libs) {
  if (file.exists(file.path(out, paste0(g, "_contam.tsv")))) next
  X <- as(readMM(file.path(inp, paste0(g, ".mtx"))), "CsparseMatrix")
  cells <- read.delim(file.path(inp, paste0(g, "_cells.tsv")), colClasses = "character")
  rownames(X) <- genes; colnames(X) <- cells[[1]]
  res <- decontX(X, z = cells$leiden, seed = 0, verbose = FALSE)
  write.table(data.frame(cell = colnames(X), contamination = res$contamination),
              file.path(out, paste0(g, "_contam.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
  sel <- colnames(X) %in% keep_cells
  D <- round(res$decontXcounts[, sel, drop = FALSE])
  writeMM(as(D, "CsparseMatrix"), file.path(out, paste0(g, "_myeloid_decont.mtx")))
  writeLines(colnames(X)[sel], file.path(out, paste0(g, "_myeloid_cells.txt")))
  cat(g, ncol(X), "cells; median contamination", round(median(res$contamination), 3), "\n")
}
if (length(commandArgs(TRUE)) == 0) writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
