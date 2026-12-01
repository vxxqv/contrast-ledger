#!/usr/bin/env Rscript

write_tsv <- function(table, path) {
    stream <- file(path, "wb")
    on.exit(close(stream))
    write.table(table, stream, sep = "\t", row.names = FALSE, quote = FALSE)
}

main <- function(args) {
    if (length(args) != 2L) {
        stop("Usage: Rscript --vanilla scripts/export_airway.R ARCHIVE OUT_DIR", call. = FALSE)
    }
    script_arg <- grep("^--file=", commandArgs(), value = TRUE)[1L]
    root <- dirname(dirname(normalizePath(sub("^--file=", "", script_arg), mustWork = TRUE)))
    lock <- jsonlite::read_json(file.path(root, "data", "airway", "source.json"), simplifyVector = TRUE)
    archive <- normalizePath(args[[1L]], mustWork = TRUE)
    out <- args[[2L]]
    if (file.exists(out)) stop("Output directory already exists: ", out, call. = FALSE)
    md5 <- function(path) unname(tools::md5sum(path)[[1L]])
    sha256 <- function(path) unname(tools::sha256sum(path)[[1L]])
    if (file.info(archive)$size != lock$archive$bytes || md5(archive) != lock$archive$md5 ||
        sha256(archive) != lock$archive$sha256) {
        stop("The archive does not match the pinned Bioconductor airway release.", call. = FALSE)
    }

    # Extract exactly one verified archive member. The other assay is unused.
    scratch <- tempfile("contrast-ledger-airway-")
    dir.create(scratch)
    on.exit(unlink(scratch, recursive = TRUE))
    member <- lock$assay$archive_member
    utils::untar(archive, files = member, exdir = scratch)
    original <- file.path(scratch, member)
    if (!file.exists(original) || md5(original) != lock$assay$archive_member_md5 ||
        sha256(original) != lock$assay$archive_member_sha256) {
        stop("Original airway RData member failed verification.", call. = FALSE)
    }
    # Load the S4 class definitions before deserializing the pinned object.
    suppressPackageStartupMessages(loadNamespace("SummarizedExperiment"))
    objects <- new.env(parent = baseenv())
    if (!identical(load(original, envir = objects), lock$assay$object)) {
        stop("Unexpected object in the original airway RData member.", call. = FALSE)
    }
    airway <- objects[[lock$assay$object]]
    counts <- SummarizedExperiment::assay(airway, lock$assay$name)
    metadata <- as.data.frame(SummarizedExperiment::colData(airway))
    samples <- data.frame(
        sample_id = as.character(metadata$Run),
        subject_id = as.character(metadata[[lock$contrast$subject_column]]),
        condition = as.character(metadata[[lock$contrast$condition_column]]),
        stringsAsFactors = FALSE
    )
    expected <- lock$sample_mapping
    if (!is.integer(counts) || anyNA(counts) || any(counts < 0L) ||
        !identical(as.integer(dim(counts)), as.integer(c(lock$assay$features, lock$assay$samples))) ||
        !identical(colnames(counts), samples$sample_id) ||
        !identical(rownames(metadata), samples$sample_id) ||
        !identical(as.character(metadata$SampleName), expected$geo_sample) ||
        !identical(samples, expected[c("sample_id", "subject_id", "condition")]) ||
        !all(colSums(counts) == expected$library_size) ||
        sum(counts) != lock$assay$total_counts ||
        is.null(rownames(counts)) || anyDuplicated(rownames(counts))) {
        stop("The assay or sample mapping differs from the pinned case.", call. = FALSE)
    }

    if (!dir.create(out, recursive = TRUE)) stop("Cannot create output directory: ", out, call. = FALSE)
    counts_path <- file.path(out, "counts.tsv")
    samples_path <- file.path(out, "samples.tsv")
    write_tsv(data.frame(gene_id = rownames(counts), counts, check.names = FALSE), counts_path)
    write_tsv(samples, samples_path)
    exported_sha256 <- list(counts = sha256(counts_path), samples = sha256(samples_path))
    if (!identical(exported_sha256, lock$exported_tsv_sha256)) {
        stop("The exported TSV bytes differ from the registered reference export.", call. = FALSE)
    }
    receipt <- list(
        schema_version = 1L,
        kind = "airway",
        title = lock$title,
        accession = lock$accession,
        geo_record = lock$geo_record,
        study_doi = lock$study_doi,
        package_doi = lock$package_doi,
        package_version = lock$version,
        package_license = lock$package_license_as_declared,
        archive = lock$archive,
        assay = lock$assay,
        archive_md5_verified = TRUE,
        member_md5_verified = TRUE,
        archive_sha256_verified = TRUE,
        member_sha256_verified = TRUE,
        contrast = lock$contrast,
        sample_mapping = lock$sample_mapping,
        exported_files_md5 = list(counts = md5(counts_path), samples = md5(samples_path)),
        exported_files_sha256 = exported_sha256
    )
    jsonlite::write_json(receipt, file.path(out, "source_receipt.json"), auto_unbox = TRUE, pretty = TRUE)
    cat(sprintf("Exported %d integer count rows for %d samples and %d complete pairs.\n",
                nrow(counts), ncol(counts), length(unique(samples$subject_id))))
}

main(commandArgs(trailingOnly = TRUE))
