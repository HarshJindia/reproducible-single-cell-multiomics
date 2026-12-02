#!/usr/bin/env Rscript
# Input: genes-by-cells raw count matrix RDS; metadata CSV: cell_id, group.
# Usage: Rscript R/monocle3_pseudotime.R counts.rds metadata.csv root_group output_dir
suppressPackageStartupMessages({library(monocle3); library(ggplot2)})
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) stop('Expected counts.rds metadata.csv root_group output_dir')
counts <- readRDS(args[1]); m <- read.csv(args[2], stringsAsFactors = FALSE)
if (!all(c('cell_id','group') %in% names(m)) || anyDuplicated(m$cell_id) || anyNA(m$cell_id)) stop('Invalid metadata')
if (is.null(rownames(counts)) || is.null(colnames(counts)) || anyDuplicated(rownames(counts)) || anyDuplicated(colnames(counts))) stop('Unique feature and cell IDs required')
if (!setequal(m$cell_id, colnames(counts))) stop('Count matrix and metadata cell IDs differ')
m <- m[match(colnames(counts), m$cell_id), , drop = FALSE]
rownames(m) <- m$cell_id
root <- rownames(m)[!is.na(m$group) & m$group == args[3]]
if (!length(root)) stop('Root group is empty')
gene_md <- data.frame(gene_short_name = rownames(counts), row.names = rownames(counts))
set.seed(42)
cds <- new_cell_data_set(counts, cell_metadata = m, gene_metadata = gene_md)
num_dim <- min(30L, nrow(cds) - 1L, ncol(cds) - 1L)
if (num_dim < 2) stop('Insufficient data for trajectory inference')
cds <- preprocess_cds(cds, num_dim = num_dim)
cds <- reduce_dimension(cds)
cds <- cluster_cells(cds)
cds <- learn_graph(cds, use_partition = TRUE)
cds <- order_cells(cds, root_cells = root)
pt <- pseudotime(cds)
dir.create(args[4], recursive = TRUE, showWarnings = FALSE)
out <- data.frame(cell_id = names(pt), group = m[names(pt), 'group'], pseudotime = as.numeric(pt), finite = is.finite(pt))
write.csv(out, file.path(args[4], 'pseudotime.csv'), row.names = FALSE)
write.csv(as.data.frame(table(out$group, out$finite)), file.path(args[4], 'reachability_qc.csv'), row.names = FALSE)
ggsave(file.path(args[4], 'trajectory.pdf'), plot_cells(cds, color_cells_by = 'pseudotime'), width = 8, height = 6)
