#!/usr/bin/env Rscript
# Usage: Rscript R/paired_edger.R counts.csv samples.csv A B output.csv
# counts.csv: feature ID first column; remaining columns are sample-group IDs.
# samples.csv: id, sample, group. Each biological sample must have both groups.
suppressPackageStartupMessages(library(edgeR))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5) stop('Expected: counts.csv samples.csv groupA groupB output.csv')
counts <- as.matrix(read.csv(args[1], row.names = 1, check.names = FALSE))
md <- read.csv(args[2], stringsAsFactors = FALSE)
if (!all(c('id','sample','group') %in% names(md))) stop('Missing metadata columns')
if (anyDuplicated(md$id) || anyDuplicated(colnames(counts))) stop('Duplicate IDs')
if (any(!is.finite(counts)) || any(counts < 0) || any(counts != floor(counts))) stop('Expected raw integer counts')
if (!setequal(md$id, colnames(counts))) stop('Count columns and metadata IDs differ')
md <- md[match(colnames(counts), md$id), , drop = FALSE]
if (anyNA(md[, c('sample','group')])) stop('Missing labels')
md$group <- factor(md$group, levels = c(args[4], args[3]))
if (anyNA(md$group) || any(table(md$sample, md$group) != 1L)) stop('Exactly one library per sample and group is required')
if (length(unique(md$sample)) < 3L) stop('At least three paired samples are required')
md$sample <- factor(md$sample)
design <- model.matrix(~sample + group, md)
if (qr(design)$rank != ncol(design)) stop('Rank-deficient design')
y <- DGEList(counts = counts, samples = md)
keep <- filterByExpr(y, design = design)
if (!any(keep)) stop('No genes pass abundance filtering')
y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
y <- estimateDisp(y, design, robust = TRUE)
fit <- glmQLFit(y, design, robust = TRUE)
test <- glmQLFTest(fit, coef = ncol(design))
result <- topTags(test, n = Inf, sort.by = 'none')$table
result$gene <- rownames(result)
write.csv(result[, c('gene', setdiff(names(result), 'gene'))], args[5], row.names = FALSE)
