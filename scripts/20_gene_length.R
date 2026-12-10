#!/usr/bin/env Rscript
# Gene genomic span (bp) per symbol from TxDb.Hsapiens.UCSC.hg38.knownGene 3.20.0 + org.Hs.eg.db 3.20.0 (for the technical-axis check).
suppressMessages({library(TxDb.Hsapiens.UCSC.hg38.knownGene); library(org.Hs.eg.db); library(GenomicFeatures); library(data.table)})
root <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), ".."))
g <- genes(TxDb.Hsapiens.UCSC.hg38.knownGene, single.strand.genes.only = TRUE)
sym <- mapIds(org.Hs.eg.db, names(g), "SYMBOL", "ENTREZID")
d <- data.table(entrez = names(g), gene = sym, span_bp = width(g))[!is.na(gene)][, .(span_bp = max(span_bp)), by = gene]
fwrite(d, file.path(root, "data/processed/gene_span_hg38.tsv"), sep = "\t"); cat(nrow(d), "genes\n")
