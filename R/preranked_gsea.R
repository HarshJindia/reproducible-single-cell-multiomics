#!/usr/bin/env Rscript
# Usage: Rscript R/preranked_gsea.R ranks.csv gene_sets.csv output.csv
# ranks.csv columns: gene, score. Gene-set table columns: pathway, gene.
suppressPackageStartupMessages(library(fgsea))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) stop('Expected ranks.csv gene_sets.csv output.csv')
r <- read.csv(args[1], stringsAsFactors = FALSE)
g <- read.csv(args[2], stringsAsFactors = FALSE)
if (!all(c('gene','score') %in% names(r)) || !all(c('gene','pathway') %in% names(g))) stop('Invalid columns')
if (anyNA(r$gene) || any(!nzchar(r$gene)) || anyDuplicated(r$gene) || any(!is.finite(r$score))) stop('Invalid ranks')
r <- r[order(-r$score, r$gene), ]
stats <- setNames(r$score, r$gene)
if (!any(stats > 0) || !any(stats < 0)) stop('Expected a signed ranking')
g <- g[complete.cases(g[, c('gene','pathway')]), ]
pathways <- lapply(split(g$gene, g$pathway), unique)
if (!length(pathways)) stop('No gene sets supplied')
set.seed(42)
res <- as.data.frame(fgseaMultilevel(pathways, stats, minSize = 10, maxSize = 500, nproc = 1))
res$leadingEdge <- vapply(res$leadingEdge, paste, character(1), collapse = ';')
# Preserves raw and adjusted p values. The chosen gene-set collection determines
# the multiple-testing family. No nominal-P cutoffs are used to filter ranks.
write.csv(res, args[3], row.names = FALSE)
