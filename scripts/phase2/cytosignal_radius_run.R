# One CytoSignal run for G2 radius tuning (checker v2 §5, decision D16).
# Parameters as in the D1 reproduction except radius and scale:
#   scale.factor = 1 (Xenium coordinates in um), r.eps.real = <radius_um>,
#   removeLowQuality(counts.thresh = 50), inferIntrScore (perm.size default 1e5 unless overridden for a
#   smoke test), inferSignif(p.thresh = 0.05, reads.thresh = 50, sig.thresh = 50), spatialFDR.
# No SPARK-X step (not used by the v2 rule). Saves a compact result, not the full object.
#
# Usage: Rscript cytosignal_radius_run.R <prep_dir> <cytosignal_db.rds> <radius_um> <real|scrambled> <out.rds> [cores=1] [seed=1] [perm.size=1e5]
args <- commandArgs(trailingOnly = TRUE)
prep <- args[1]; dbf <- args[2]; radius <- as.numeric(args[3]); coords <- args[4]; outf <- args[5]
ncores <- if (length(args) >= 6) as.integer(args[6]) else 1L
seed <- if (length(args) >= 7) as.integer(args[7]) else 1L
perm <- if (length(args) >= 8) as.numeric(args[8]) else 1e5
stopifnot(coords %in% c("real", "scrambled"), radius %in% c(15, 30, 50, 100, 200) || perm < 1e5)
suppressPackageStartupMessages({ library(cytosignal); library(Matrix) })
t0 <- Sys.time()
msg <- function(...) cat(format(Sys.time(), "%F %T"), " ", ..., "\n", sep = "")
msg("cytosignal ", as.character(packageVersion("cytosignal")), "; prep ", prep, "; radius ", radius, " um; coords ", coords,
    "; perm.size ", perm, "; cores ", ncores, "; seed ", seed)

dge <- as(readMM(file.path(prep, "counts.mtx")), "CsparseMatrix")
rownames(dge) <- readLines(file.path(prep, "genes.txt")); colnames(dge) <- readLines(file.path(prep, "barcodes.txt"))
loc <- read.csv(file.path(prep, if (coords == "real") "loc.csv" else "loc_scrambled.csv"), row.names = 1)
loc <- as.matrix(loc[colnames(dge), c("x", "y")])
ct <- read.csv(file.path(prep, "celltypes.csv")); clusters <- factor(ct$celltype[match(colnames(dge), ct$cell)])
names(clusters) <- colnames(dge)
db <- readRDS(dbf)

set.seed(seed)
cs <- createCytoSignal(raw.data = dge, cells.loc = loc, clusters = clusters)
cs <- addIntrDB(cs, db$g_to_u, db$db.diff, db$db.cont, db$intr.index)
cs <- removeLowQuality(cs, counts.thresh = 50)
cs <- changeUniprot(cs)
cs <- inferEpsParams(cs, scale.factor = 1, r.eps.real = radius)
cs <- findNN(cs)
cs <- imputeLR(cs)
cs <- inferIntrScore(cs, perm.size = perm, numCores = ncores)
cs <- inferSignif(cs, p.thresh = 0.05, reads.thresh = 50, sig.thresh = 50)

slots <- setdiff(names(cs@lrscore), "default")
res <- lapply(setNames(slots, slots), function(s) list(
  tested = colnames(cs@lrscore[[s]]@score),
  result = cs@lrscore[[s]]@res.list$result,
  result.hq = names(cs@lrscore[[s]]@res.list$result.hq),
  log = cs@lrscore[[s]]@log))
out <- list(prep = normalizePath(prep), db = normalizePath(dbf), radius = radius, coords = coords, seed = seed,
            perm.size = perm, cells_after_qc = colnames(cs@counts), clusters = clusters[colnames(cs@counts)],
            parameters = cs@parameters, slots = res, minutes = as.numeric(difftime(Sys.time(), t0, units = "mins")),
            sessionInfo = capture.output(sessionInfo()))
saveRDS(out, outf)
for (s in slots) msg(s, ": tested ", length(res[[s]]$tested), ", with significant cells ", length(res[[s]]$result),
                     ", high-quality ", length(res[[s]]$result.hq))
msg("done in ", round(out$minutes, 1), " min")
