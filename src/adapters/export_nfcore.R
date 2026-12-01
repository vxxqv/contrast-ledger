#!/usr/bin/env Rscript

# Export the count assay held by the DESeqDataSet produced by differentialabundance 2.0.0.
main <- function(args) {
    if (length(args) != 4L)
        stop("Usage: Rscript export_nfcore.R OBJECT.rds EXPECTED_SHA256 MAP.tsv OUT_DIR", call. = FALSE)
    sha <- function(path) unname(tools::sha256sum(path)[[1L]])
    object_sha <- sha(args[1L])
    if (!grepl("^[a-f0-9]{64}$", args[2L]) || object_sha != args[2L])
        stop("Input object SHA-256 differs from the supplied record.", call. = FALSE)
    if (file.exists(args[4L])) stop("Choose a fresh export directory.", call. = FALSE)
    suppressPackageStartupMessages(library(DESeq2))
    object <- readRDS(args[1L])
    if (!is(object, "DESeqDataSet") || !("counts" %in% SummarizedExperiment::assayNames(object)))
        stop("Expected a DESeqDataSet with a counts assay.", call. = FALSE)
    original <- DESeq2::counts(object, normalized = FALSE, replaced = FALSE)
    valid_names <- function(x) length(x) > 0L && !anyNA(x) && all(nzchar(x)) &&
        !any(grepl("[\t\r\n]", x)) && all(trimws(x) == x) && !anyDuplicated(x)
    if (!is.integer(original) || anyNA(original) || any(original < 0L) ||
        !valid_names(rownames(original)) || !valid_names(colnames(original)))
        stop("The stored assay requires unique gene/sample IDs and original nonnegative integers.", call. = FALSE)
    map <- read.delim(args[3L], check.names = FALSE, colClasses = "character", quote = "", comment.char = "",
                      na.strings = character(), fileEncoding = "UTF-8")
    required <- c("upstream_sample", "sample_id", "subject_id", "condition")
    if (!identical(names(map), required) || !valid_names(map$upstream_sample) || !valid_names(map$sample_id) ||
        !setequal(map$upstream_sample, colnames(original)))
        stop("Provide a one-to-one map covering every stored sample, with the four documented column names.", call. = FALSE)
    aligned <- map[match(colnames(original), map$upstream_sample), , drop = FALSE]
    colnames(original) <- aligned$sample_id
    out <- args[4L]
    if (!dir.create(out, recursive = TRUE)) stop("Could not create the export directory.", call. = FALSE)
    write_tsv <- function(value, path) {
        conn <- file(path, "wb")
        on.exit(close(conn))
        write.table(value, conn, sep = "\t", quote = FALSE, row.names = FALSE, fileEncoding = "UTF-8")
    }
    paths <- file.path(out, c("counts.tsv", "samples.tsv"))
    write_tsv(data.frame(gene_id = rownames(original), original, check.names = FALSE), paths[1L])
    write_tsv(aligned[, required[-1L], drop = FALSE], paths[2L])
    keys <- c("counts", "samples")
    receipt <- list(schema_version = 1L, kind = "nfcore_differentialabundance", adapter_version = 1L,
        upstream_pipeline = "nf-core/differentialabundance", supported_upstream_version = "2.0.0",
        object_sha256 = object_sha, mapping_sha256 = sha(args[3L]), assay = "counts",
        normalized = FALSE, replaced = FALSE, features = nrow(original), samples = ncol(original),
        column_map = aligned, exported_files_sha256 = setNames(as.list(vapply(paths, sha, "")), keys),
        exported_files_md5 = setNames(as.list(unname(tools::md5sum(paths))), keys))
    jsonlite::write_json(receipt, file.path(out, "source_receipt.json"), auto_unbox = TRUE, pretty = TRUE)
    cat(sprintf("Exported %d original integer features and %d explicitly mapped samples.\n", nrow(original), ncol(original)))
}

main(commandArgs(trailingOnly = TRUE))
