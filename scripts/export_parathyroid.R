#!/usr/bin/env Rscript

# Preserve one biological sample per patient and treatment at the prespecified time.
main <- function(args) {
    if (length(args) != 2L) stop("Usage: export_parathyroid.R ARCHIVE NEW_OUTPUT_DIRECTORY")
    script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L])
    root <- dirname(dirname(normalizePath(script)))
    lock <- jsonlite::read_json(file.path(root, "data", "parathyroid", "source.json"), simplifyVector = FALSE)
    archive <- normalizePath(args[[1L]], mustWork = TRUE)
    out <- args[[2L]]
    hash <- function(f) unname(tools::sha256sum(f)[[1L]])
    if (file.exists(out)) stop("Choose a new destination.")
    if (file.info(archive)$size != lock$archive$bytes || hash(archive) != lock$archive$sha256 ||
        unname(tools::md5sum(archive)[[1L]]) != lock$archive$md5) stop("Source archive differs from Bioconductor 3.19.")
    scratch <- tempfile("parathyroid-")
    dir.create(scratch)
    on.exit(unlink(scratch, recursive = TRUE))
    member <- lock$assay$member
    utils::untar(archive, files = member, exdir = scratch)
    path <- file.path(scratch, member)
    if (hash(path) != lock$assay$sha256) stop("Gene-level assay member failed its digest check.")
    suppressPackageStartupMessages(loadNamespace("SummarizedExperiment"))
    objects <- new.env(parent = baseenv())
    stopifnot(identical(load(path, envir = objects), lock$assay$object))
    experiment <- objects[[lock$assay$object]]
    x <- SummarizedExperiment::assay(experiment, lock$assay$assay)
    meta <- as.data.frame(SummarizedExperiment::colData(experiment))
    stopifnot(is.integer(x), !anyNA(x), all(x >= 0L), all(dim(x) == c(lock$assay$features, lock$assay$runs)),
              !is.null(rownames(x)), !anyDuplicated(rownames(x)), nrow(meta) == ncol(x), !anyDuplicated(meta$run))
    want <- as.character(meta$time) == lock$time &
        as.character(meta$treatment) %in% unlist(lock$contrast, use.names = FALSE)
    declared <- unlist(lapply(lock$sample_mapping, "[[", "runs"), use.names = FALSE)
    stopifnot(!anyDuplicated(declared), setequal(as.character(meta$run[want]), declared))
    samples <- do.call(rbind, lapply(lock$sample_mapping, function(s)
        data.frame(sample_id = s$sample_id, subject_id = s$subject_id, condition = s$condition)))
    values <- lapply(lock$sample_mapping, function(s) {
        idx <- match(unlist(s$runs), meta$run)
        stopifnot(!anyNA(idx), all(as.character(meta$experiment[idx]) == s$experiment),
                  all(as.character(meta$patient[idx]) == s$subject_id),
                  all(as.character(meta$treatment[idx]) == s$condition),
                  length(unique(as.character(meta$sample[idx]))) == 1L)
        total <- rowSums(x[,idx,drop=FALSE])
        stopifnot(max(total) <= .Machine$integer.max)
        as.integer(total)
    })
    counts <- data.frame(gene_id = rownames(x), setNames(values, samples$sample_id), check.names = FALSE)
    stopifnot(all(table(samples$subject_id, samples$condition) == 1L),
              sum(as.matrix(counts[-1L])) == sum(x[,want,drop=FALSE]))
    if (!dir.create(out, recursive = TRUE)) stop("Could not create output.")
    save_table <- function(data, name) {
        f <- file.path(out,name)
        stream <- file(f,"wb")
        tryCatch(write.table(data,stream,sep="\t",row.names=FALSE,quote=FALSE), finally=close(stream))
        hash(f)
    }
    digests <- list(counts=save_table(counts,"counts.tsv"), samples=save_table(samples,"samples.tsv"))
    if (!identical(digests,lock$exported_tsv_sha256)) stop("Exported bytes differ from the registered 48-hour case.")
    receipt <- c(lock[c("schema_version","kind","title","accession","study_doi","package","package_version",
                        "package_license","time","contrast","archive","assay","sample_mapping")],
                 list(technical_run_rule="Sum integer counts within the same registered SRX biological sample.",
                      exported_files_sha256=digests))
    jsonlite::write_json(receipt,file.path(out,"source_receipt.json"),auto_unbox=TRUE,pretty=TRUE)
    cat(sprintf("Verified %d genes, %d selected sequencing runs, %d biological samples and four matched patients.\n",
                nrow(counts),sum(want),nrow(samples)))
}
main(commandArgs(trailingOnly=TRUE))
