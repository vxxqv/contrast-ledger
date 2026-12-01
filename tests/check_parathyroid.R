#!/usr/bin/env Rscript

# Reconstruct each biological sample directly from the original metadata and assay.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Use ARCHIVE EXPORTED_INPUT_DIRECTORY.")
scratch <- tempfile("parathyroid-check-")
check <- function() {
    dir.create(scratch)
    on.exit(unlink(scratch, recursive = TRUE))
    member <- "parathyroidSE/data/parathyroidGenesSE.RData"
    stopifnot(unname(tools::sha256sum(args[[1]])[[1]]) ==
              "25db86879db8e5df256c0ac17d1fff39332bf2e7ab72a9ae4557441083f56ca0")
    utils::untar(args[[1]], files = member, exdir = scratch)
    store <- new.env(parent = baseenv())
    load(file.path(scratch, member), envir = store)
    exp <- store$parathyroidGenesSE
    raw <- SummarizedExperiment::assay(exp, "counts")
    meta <- as.data.frame(SummarizedExperiment::colData(exp))
    samples <- read.delim(file.path(args[[2]], "samples.tsv"), colClasses = "character")
    exported <- read.delim(file.path(args[[2]], "counts.tsv"), row.names = 1, check.names = FALSE)
    stopifnot(identical(rownames(raw), rownames(exported)), nrow(exported) == 63193L,
              identical(samples$sample_id, colnames(exported)), nrow(samples) == 8L)
    used <- integer()
    for (sample in seq_len(nrow(samples))) {
        want <- which(as.character(meta$patient) == samples$subject_id[sample] &
                      as.character(meta$treatment) == samples$condition[sample] &
                      as.character(meta$time) == "48h")
        stopifnot(length(want) >= 1L, length(unique(meta$experiment[want])) == 1L)
        reconstructed <- Reduce(\(a,b) a + b, lapply(want, \(i) as.integer(raw[,i])))
        stopifnot(identical(reconstructed, exported[[sample]]))
        used <- c(used, want)
    }
    stopifnot(length(used) == 9L, !anyDuplicated(used), all(table(samples$subject_id, samples$condition) == 1L))
    cat(sprintf("Matched all %d exported integer counts using patient, treatment and time for %d biological samples from %d runs.\n",
                nrow(exported) * ncol(exported), nrow(samples), length(used)))
}
check()
