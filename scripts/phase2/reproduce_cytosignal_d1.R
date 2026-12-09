# Phase 2, task 1: reproduce a published CytoSignal result with the authors' code.
#
# Target: Liu et al. 2026 (Nature Genetics, doi 10.1038/s41588-026-02624-9),
# Visium HD mouse embryo section D1 (GEO GSE291088 / GSM8829021, 16 um bins).
# The paper validated Spp1-Cd44 on an adjacent D1 section by PLA (Fig. 4).
#
# Reference: the authors' deposited object (Zenodo 14941008,
#   cs-obj_D1_16um-2025-03-28.rds, md5 546f94f3ac3f4cbe5577967ca9ae31cd).
# Parameters read from that object (its @parameters, @log and lrscore logs):
#   CytoSignal 0.2.1 (we use git commit 5704f98, the last commit before the
#   object's timestamp 2025-03-28 20:08), coordinates = negated Visium HD
#   array (col,row) bin indices (1 unit = 16 um, so scale.factor = 16 and
#   r.diffuse.scale = 12.5), removeLowQuality(counts.thresh = 50, gene.thresh = 50),
#   inferIntrScore defaults (perm.size 1e5, recep.smooth FALSE),
#   inferSignif(p.thresh = 0.05, reads.thresh = 50, sig.thresh = 50).
#   These are recovered from the deposited object, not stated in the paper.
#
# Usage: Rscript reproduce_cytosignal_d1.R <gse291088_dir> <out_dir> <R_lib_or_default> [numCores] [seed]

args <- commandArgs(trailingOnly = TRUE)
data.dir <- args[1]; out.dir <- args[2]; rlib <- args[3]
ncores <- if (length(args) >= 4) as.integer(args[4]) else 1L
seed <- if (length(args) >= 5) as.integer(args[5]) else 42L
if (rlib != "default") .libPaths(c(rlib, .libPaths()))
suppressPackageStartupMessages({ library(cytosignal); library(Matrix) })
# CytoSignal 0.2.1 calls `%||%`, which base R only provides from R 4.4; we run
# R 4.3.3. Define it with base R 4.4's exact semantics (no behavioural change).
if (!exists("%||%", baseenv())) `%||%` <- function(x, y) if (is.null(x)) y else x
dir.create(out.dir, showWarnings = FALSE, recursive = TRUE)
logf <- file.path(out.dir, "run.log")
log <- function(...) { m <- paste0(format(Sys.time(), "%F %T"), "  ", ...); cat(m, "\n"); cat(m, "\n", file = logf, append = TRUE) }
log("R ", R.version.string, "; cytosignal ", as.character(packageVersion("cytosignal")),
    " from ", find.package("cytosignal"), "; Matrix ", as.character(packageVersion("Matrix")),
    "; seed ", seed, "; cores ", ncores)

p <- function(f) file.path(data.dir, paste0("GSM8829021_D1-16um-", f))

## ---- load data -------------------------------------------------------------
dge <- readMM(gzfile(p("matrix.mtx.gz")))
bc <- readLines(gzfile(p("barcodes.tsv.gz")))
ft <- read.delim(gzfile(p("features.tsv.gz")), header = FALSE)
rownames(dge) <- make.unique(ft$V2); colnames(dge) <- bc
dge <- as(dge, "CsparseMatrix")
# tissue_positions.parquet.gz was converted to CSV with pandas (arrow not installed):
#   pd.read_parquet(...).to_csv("GSM8829021_D1-16um-tissue_positions.csv.gz", index=False)
pos <- read.csv(gzfile(p("tissue_positions.csv.gz")))
rownames(pos) <- pos$barcode
cl <- read.csv(gzfile(p("clusters_graphclust.csv.gz")))
keep <- intersect(cl$Barcode, colnames(dge))
dge <- dge[, keep]
loc <- cbind(x = -pos[keep, "array_col"], y = -pos[keep, "array_row"])
rownames(loc) <- keep
clusters <- factor(cl$Cluster[match(keep, cl$Barcode)]); names(clusters) <- keep
log("bins ", ncol(dge), "; genes ", nrow(dge))

## ---- authors' pipeline -----------------------------------------------------
set.seed(seed)
cs <- createCytoSignal(raw.data = dge, cells.loc = loc, clusters = clusters)
cs <- addIntrDB(cs, g_to_u, db.diff, db.cont, inter.index)
cs <- removeLowQuality(cs, counts.thresh = 50)
cs <- changeUniprot(cs)
cs <- inferEpsParams(cs, scale.factor = 16)
cs <- findNN(cs)
cs <- imputeLR(cs)
cs <- inferIntrScore(cs, numCores = ncores)
cs <- inferSignif(cs, p.thresh = 0.05, reads.thresh = 50, sig.thresh = 50)
saveRDS(cs, file.path(out.dir, "cs_D1_16um_presparkx.rds"))   # checkpoint before SPARK-X
log("checkpoint saved (before SPARK-X)")
cs <- rankIntrSpatialVar(cs)
log("after QC: ", ncol(cs@counts), " locations, ", nrow(cs@raw.counts), " genes; r.diffuse.scale ",
    cs@parameters$r.diffuse.scale, "; sigma.scale ", signif(cs@parameters$sigma.scale, 4))
saveRDS(cs, file.path(out.dir, "cs_D1_16um.rds"))
writeLines(capture.output(sessionInfo()), file.path(out.dir, "sessionInfo.txt"))
log("done")
