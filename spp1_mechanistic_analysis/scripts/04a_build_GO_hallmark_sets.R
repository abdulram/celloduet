# Build GO (BP/MF/CC) and Hallmark gene sets as mouse Ensembl IDs restricted to the tested universe.
# GO annotations: org.Hs.eg.db (Bioconductor 3.18 build shipped by Debian/Ubuntu apt), propagated (GO2ALLEGS),
# evidence codes all except IEA-free filtering is not applied (documented). Human -> mouse by case-insensitive
# symbol identity (approximate ortholog mapping; no ortholog database reachable).
suppressMessages({library(org.Hs.eg.db); library(GO.db); library(AnnotationDbi)})
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("--file=", "", args[grep("--file=", args)])))
root <- dirname(here); repo <- dirname(root)
od <- file.path(root, "gene_sets/global"); dir.create(od, FALSE, TRUE)
de <- read.delim(file.path(root, "results/differential_expression/complete_differential_expression.tsv"))
uni <- de[!is.na(de$stat) & de$gene_biotype == "protein_coding" & !is.na(de$gene_name), ]
uni <- uni[!duplicated(toupper(uni$gene_name)), ]
map <- setNames(uni$gene_id, toupper(uni$gene_name))

eg2sym <- AnnotationDbi::toTable(org.Hs.egSYMBOL)
g2a <- AnnotationDbi::toTable(org.Hs.egGO2ALLEGS)       # propagated GO -> Entrez
g2a <- unique(g2a[, c("go_id", "gene_id", "Ontology")])
g2a$sym <- toupper(eg2sym$symbol[match(g2a$gene_id, eg2sym$gene_id)])
g2a$mm <- map[g2a$sym]
g2a <- g2a[!is.na(g2a$mm), ]
terms <- AnnotationDbi::Term(GOTERM)
write_gmt <- function(lst, desc, f) {
  con <- file(f, "w"); for (n in names(lst)) writeLines(paste(c(n, desc[[n]], unique(lst[[n]])), collapse = "\t"), con); close(con)
}
for (ont in c("BP", "MF", "CC")) {
  x <- g2a[g2a$Ontology == ont, ]
  l <- split(x$mm, x$go_id); l <- lapply(l, unique)
  n <- lengths(l); l <- l[n >= 15 & n <= 500]
  nm <- paste0("GO", ont, "_", gsub("[^A-Za-z0-9]+", "_", terms[names(l)]), "__", sub(":", "", names(l)))
  desc <- setNames(as.list(paste0(names(l), " | ", terms[names(l)])), nm); names(l) <- nm
  write_gmt(l, desc, file.path(od, paste0("GO_", ont, "_mouse_ensembl.gmt")))
  cat(ont, length(l), "sets\n")
}
# Hallmark
hl <- strsplit(readLines(file.path(repo, "sorted_glia_55ZS67/data/h.all.v7.0.symbols.gmt")), "\t")
h <- setNames(lapply(hl, function(v) unique(na.omit(map[toupper(v[-(1:2)])]))), sapply(hl, `[`, 1))
h <- h[lengths(h) >= 10]
write_gmt(h, setNames(as.list(rep("MSigDB_Hallmark_v7.0_human_symbol_mapped", length(h))), names(h)), file.path(od, "Hallmark_v7.0_mouse_ensembl.gmt"))
cat("Hallmark", length(h), "sets\n")
# mapping coverage report
hs <- unique(toupper(eg2sym$symbol))
cov <- data.frame(item = c("tested protein-coding genes (unique symbol)", "of which symbol matches a human org.Hs.eg.db symbol",
                           "GO_db_version", "org.Hs.eg.db_version", "org.Hs.eg.db GO source date"),
                  value = c(nrow(uni), sum(names(map) %in% hs), as.character(packageVersion("GO.db")),
                            as.character(packageVersion("org.Hs.eg.db")),
                            paste(org.Hs.eg_dbInfo()[org.Hs.eg_dbInfo()$name %in% c("GOSOURCEDATE", "EGSOURCEDATE"), "value"], collapse = "; ")))
write.table(cov, file.path(od, "GO_mapping_coverage.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(cov)
