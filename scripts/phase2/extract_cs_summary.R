# Extract a compact, comparable summary from a CytoSignal object so two large
# objects never need to sit in memory together.
# Saves: cell/gene sets, parameters, per-slot score matrices (dgCMatrix),
# significant-location lists (result, result.hq) and the SPARK-X ranking.
#
# Usage: Rscript extract_cs_summary.R <cs.rds> <out.rds> <R_lib_or_default>
args <- commandArgs(trailingOnly = TRUE)
if (args[3] != "default") .libPaths(c(args[3], .libPaths()))
suppressPackageStartupMessages({ library(cytosignal); library(Matrix) })
a <- readRDS(args[1])
slots <- c("diffusion-Raw_smooth", "contact-Raw_smooth", "Raw-Raw_smooth")
out <- list(
  version = a@version, cells = colnames(a@counts), genes = rownames(a@raw.counts),
  parameters = a@parameters[c("r.diffuse.scale", "sigma.scale")],
  qc_log = a@log, inter.index = a@intr.valid$intr.index,
  slots = lapply(setNames(slots, slots), function(s) {
    x <- a@lrscore[[s]]
    list(score = x@score, result = x@res.list$result, result.hq = x@res.list$result.hq,
         result.spx = x@res.list$result.spx, log = x@log)
  })
)
saveRDS(out, args[2])
cat("saved", args[2], "\n")
