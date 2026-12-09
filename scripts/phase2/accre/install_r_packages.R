# Versions used in the container run (record): R 4.3.3, edgeR 4.0.16, limma 3.58.1,
# variancePartition 1.32.5, BiocParallel 1.36.0, Matrix 1.6.5.
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(version = "3.18", ask = FALSE)
BiocManager::install(c("edgeR", "limma", "variancePartition", "BiocParallel"), ask = FALSE)
