#!/usr/bin/env Rscript
# Explore features of an existing Seurat object without changing its clustering.
# Usage: Rscript R/seurat_feature_plots.R object.rds assay features.txt group_by output_dir
suppressPackageStartupMessages({library(Seurat); library(ggplot2)})
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5L) stop('Expected object.rds assay features.txt group_by output_dir')
obj <- readRDS(args[1]); features <- unique(trimws(readLines(args[3])))
features <- features[nzchar(features)]
if (!args[2] %in% Assays(obj) || !args[4] %in% colnames(obj[[]])) stop('Unknown assay or grouping column')
DefaultAssay(obj) <- args[2]
available <- features[features %in% rownames(obj[[args[2]]])]
if (!length(available)) stop('None of the requested features are present')
dir.create(args[5], recursive = TRUE, showWarnings = FALSE)
write.csv(data.frame(feature = features, present = features %in% available), file.path(args[5], 'feature_coverage.csv'), row.names = FALSE)
ggsave(file.path(args[5], 'dotplot.pdf'), DotPlot(obj, features = available, group.by = args[4]) + RotatedAxis(), width = max(8, length(available) * .35), height = 6)
if ('umap' %in% Reductions(obj)) {
  ggsave(file.path(args[5], 'embedding.pdf'), DimPlot(obj, reduction = 'umap', group.by = args[4]), width = 8, height = 6)
}
