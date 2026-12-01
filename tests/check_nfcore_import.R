#!/usr/bin/env Rscript

# A fresh, genuinely paired in-memory DESeqDataSet checks versioned object and column mapping.
main <- function(args) {
    stopifnot(length(args) == 1L)
    out <- args[[1L]]
    if (file.exists(out) || !dir.create(out, recursive = TRUE)) stop("Choose a fresh directory")
    suppressPackageStartupMessages(library(DESeq2))
    ids <- c("orig4", "orig1", "orig3", "orig2")
    x <- matrix(1:24, 6, dimnames = list(paste0("g", 1:6), ids))
    meta <- data.frame(subject = factor(c("b", "a", "b", "a")),
                       condition = factor(c("treated","ref","ref","treated")), row.names = ids)
    dds <- DESeqDataSetFromMatrix(x, meta, ~ subject + condition)
    path <- file.path(out, "paired.rds")
    saveRDS(dds, path)
    map <- data.frame(upstream_sample = ids, sample_id = toupper(ids), subject_id = as.character(meta$subject),
                      condition = as.character(meta$condition))
    mapping <- file.path(out, "map.tsv")
    write.table(map[c(3,2,4,1),], mapping, sep = "\t", row.names = FALSE, quote = FALSE)
    digest <- unname(tools::sha256sum(path)[[1L]])
    script <- normalizePath(file.path("src","adapters","export_nfcore.R"))
    export <- file.path(out, "export")
    engine <- file.path(R.home("bin"), "Rscript")
    call_export <- function(hash, target)
        system2(engine, c("--vanilla", shQuote(script), shQuote(path), hash, shQuote(mapping), shQuote(target)))
    stopifnot(call_export(digest, export) == 0L)
    imported <- read.delim(file.path(export, "counts.tsv"), check.names=FALSE)
    stopifnot(identical(names(imported), c("gene_id",toupper(ids))), identical(imported$gene_id, rownames(x)),
              all(as.matrix(imported[-1L]) == unname(x)))
    sheet <- read.delim(file.path(export, "samples.tsv"))
    stopifnot(identical(sheet$sample_id, map$sample_id), identical(sheet$subject_id, map$subject_id))
    stopifnot(call_export(paste(rep("f",64),collapse=""),file.path(out,"bad-digest")) != 0L)
    map$upstream_sample[2L] <- map$upstream_sample[1L]
    write.table(map, mapping, sep = "\t", row.names=FALSE, quote=FALSE)
    stopifnot(call_export(digest,file.path(out,"bad-map")) != 0L)
    cat("Verified 24 synthetic integer values, reordered sample mapping, digest rejection and duplicate rejection.\n")
}
main(commandArgs(trailingOnly = TRUE))
