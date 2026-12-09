# Convert resources/lr_db_v1/*.csv (from build_lr_db.py) into CytoSignal DB objects
# with cytosignal::formatLRDB (v0.5.1). Output: resources/lr_db_v1/cytosignal_db.rds
# holding list(g_to_u, db.diff, db.cont, inter.index) for addIntrDB().
# Usage: Rscript make_cytosignal_db.R <lr_db_dir>
suppressPackageStartupMessages(library(cytosignal))
d <- commandArgs(trailingOnly = TRUE)[1]
rd <- function(f) read.csv(file.path(d, f), stringsAsFactors = FALSE, na.strings = c("", "NA"))
it <- rd("interaction_type.csv"); lg <- rd("ligands.csv"); rc <- rd("receptors.csv"); g2u <- rd("g_to_u.csv")
db <- formatLRDB(it, lg, rc, g2u)
db$g_to_u <- g2u
# sanity: every interaction has >= 1 ligand and >= 1 receptor UniProt, none NA
for (k in c("db.diff", "db.cont")) {
  x <- db[[k]]
  stopifnot(!any(is.na(names(x$ligands))), !any(is.na(names(x$receptors))))
  cat(k, ": interactions", nlevels(droplevels(x$combined)), "; ligand-only ids",
      length(setdiff(levels(droplevels(x$ligands)), levels(droplevels(x$receptors)))), "\n")
}
cat("inter.index rows", nrow(db$intr.index), "\n")
spp <- db$intr.index[grepl("^SPP1", db$intr.index$partner_a), ]
print(spp)
saveRDS(db, file.path(d, "cytosignal_db.rds"))
cat("cytosignal", as.character(packageVersion("cytosignal")), "\n")
