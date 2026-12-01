#!/usr/bin/env Rscript
# Independently reconstruct the model from a raw count table and sample sheet.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 5L || length(args) > 6L) {
    stop("Usage: Rscript tests/check_fit.R COUNTS SAMPLES RESULTS REFERENCE TARGET [TRUTH]", call. = FALSE)
}
suppressPackageStartupMessages(library(DESeq2))
stopifnot(as.character(packageVersion("DESeq2")) == "1.54.0")

original <- read.delim(args[[1L]], row.names = "gene_id", check.names = FALSE, quote = "", comment.char = "")
samples <- read.delim(args[[2L]], row.names = "sample_id", check.names = FALSE, quote = "", comment.char = "")
reference <- args[[4L]]
target <- args[[5L]]
stopifnot(setequal(rownames(samples), colnames(original)), all(unlist(original) >= 0))

samples$subject_id <- factor(samples$subject_id)
samples$condition <- factor(samples$condition, levels = c(reference, target))
sorted_rows <- order(samples$subject_id, samples$condition, rownames(samples), method = "radix")
samples <- samples[sorted_rows, , drop = FALSE]
original <- as.matrix(original[order(rownames(original), method = "radix"), rownames(samples), drop = FALSE])
stopifnot(all(table(samples$subject_id, samples$condition) == 1L))

eligible <- apply(original, 1L, function(row) length(which(row >= 10L)) >= 2L)
baseline <- DESeqDataSetFromMatrix(original[eligible, , drop = FALSE], samples, ~ subject_id + condition)
baseline <- DESeq(baseline, test = "Wald", fitType = "parametric", sfType = "ratio",
                  minReplicatesForReplace = Inf, parallel = FALSE, quiet = TRUE)
matrix <- model.matrix(~ subject_id + condition, samples)
stopifnot(qr(matrix)$rank == ncol(matrix), nrow(matrix) > ncol(matrix))
baseline <- as.data.frame(results(
    baseline, contrast = c("condition", target, reference), alpha = 0.05,
    cooksCutoff = qf(.99, ncol(matrix), nrow(matrix) - ncol(matrix)),
    independentFiltering = TRUE, pAdjustMethod = "BH", lfcThreshold = 0
))
observed <- read.delim(args[[3L]], row.names = "gene_id", check.names = FALSE, na.strings = "NA",
                       quote = "", comment.char = "")
stopifnot(identical(rownames(observed), rownames(baseline)), identical(colnames(observed), colnames(baseline)))
a <- as.matrix(observed)
b <- as.matrix(baseline)
stopifnot(identical(is.na(a), is.na(b)))
finite <- !is.na(b)
deviation <- abs(a[finite] - b[finite])
stopifnot(all(deviation <= (1e-8 + 1e-7 * abs(b[finite]))))

if (length(args) == 6L) {
    truth <- read.delim(args[[6L]], row.names = "gene_id")
    estimate <- observed[rownames(truth), "log2FoldChange"]
    up <- estimate[truth$planted_direction == "up"]
    down <- estimate[truth$planted_direction == "down"]
    stopifnot(length(up) == 24L, length(down) == 24L, all(up > 0), all(down < 0),
              median(up) > 1.5, median(down) < -1.5,
              !any(rownames(truth)[truth$planted_direction == "low"] %in% rownames(observed)))
    cat("All 48 planted signs recovered. All 24 engineered low-count genes were filtered.\n")
}
cat(sprintf("Direct DESeq2 parity: %d genes, %d compared numeric fields, maximum absolute delta %.3g.\n",
            nrow(observed), sum(finite), max(deviation)))
