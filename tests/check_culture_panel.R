#!/usr/bin/env Rscript

# Regroup the source assay with matrix rowsum, independently of the exporter's per-sample loop.
args <- commandArgs(TRUE)
if(length(args)!=3L) stop("Usage: check_culture_panel.R ARCHIVE PANEL_DIRECTORY NEW_CHECK_JSON")
if(file.exists(args[[3]])) stop("Choose a new check file.")
main <- function(archive,root,output){
    reg <- jsonlite::read_json(file.path(root,"panel_manifest.json"))
    script <- sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[[1]])
    lock <- jsonlite::read_json(file.path(dirname(dirname(normalizePath(script))),"data","parathyroid","source.json"))
    stopifnot(unname(tools::sha256sum(archive))==lock$archive$sha256)
    tmp <- tempfile()
    dir.create(tmp)
    on.exit(unlink(tmp,recursive=TRUE))
    utils::untar(archive,files=lock$assay$member,exdir=tmp)
    member <- file.path(tmp,lock$assay$member)
    stopifnot(unname(tools::sha256sum(member))==lock$assay$sha256)
    suppressPackageStartupMessages(library(SummarizedExperiment))
    load(member)
    counts <- assay(parathyroidGenesSE)
    meta <- as.data.frame(colData(parathyroidGenesSE))
    totals <- t(rowsum(t(counts),as.character(meta$sample),reorder=FALSE))
    diag <- list()
    fields <- 0
    for(id in names(reg$contrasts)){
        c <- reg$contrasts[[id]]
        base <- file.path(root,"inputs",id)
        sheet <- read.delim(file.path(base,"samples.tsv"),colClasses="character",check.names=FALSE)
        observed <- read.delim(file.path(base,"counts.tsv"),check.names=FALSE)
        normal <- unique(meta[as.character(meta$time)==c$time & as.character(meta$treatment) %in% c(c$reference,c$target),
                              c("sample","patient","treatment")])
        eligible <- intersect(as.character(normal$patient[normal$treatment==c$target]),
                              as.character(normal$patient[normal$treatment==c$reference]))
        normal <- normal[normal$patient %in% eligible,]
        stopifnot(setequal(sheet$sample_id,as.character(normal$sample)),
                  setequal(sheet$subject_id,eligible),identical(rownames(totals),observed$gene_id),
                  identical(names(observed)[-1L],sheet$sample_id))
        ix <- match(sheet$sample_id,normal$sample)
        stopifnot(all(sheet$condition == as.character(normal$treatment[ix])),
                  all(sheet$subject_id == as.character(normal$patient[ix])))
        expected <- totals[,sheet$sample_id,drop=FALSE]
        stopifnot(all(expected == as.matrix(observed[-1])))
        fields <- fields+length(expected)
        diag[[id]] <- list(pairs=length(eligible),count_values=length(expected),max_absolute_difference=0L)
    }
    jsonlite::write_json(list(source_sha256=reg$archive_sha256,contrasts=diag,total_count_values=fields),
                         output,auto_unbox=TRUE,pretty=TRUE)
    cat(sprintf("Independently reconstructed %d integer values across %d signed comparisons.\n",fields,length(diag)))
}
main(args[[1]],args[[2]],args[[3]])
