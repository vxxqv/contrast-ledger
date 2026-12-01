#!/usr/bin/env Rscript

# Export repeated treatments using the biological sample recorded for each run.
main <- function(args) {
    if (length(args) != 2L) stop("Usage: export_culture_panel.R VERIFIED_ARCHIVE NEW_DIRECTORY")
    script <- sub("^--file=", "", grep("^--file=",commandArgs(),value=TRUE)[1L])
    root <- dirname(dirname(normalizePath(script)))
    registry_path <- file.path(root,"data","parathyroid","source.json")
    reg <- jsonlite::read_json(registry_path)
    sha <- function(p) unname(tools::sha256sum(p)[[1]])
    archive <- normalizePath(args[[1]])
    if (file.info(archive)$size != reg$archive$bytes || sha(archive) != reg$archive$sha256)
        stop("The source archive differs from the registered parathyroidSE distribution.")
    if (file.exists(args[[2]])) stop("Choose a new output directory.")
    dir.create(args[[2]],recursive=TRUE)
    out <- normalizePath(args[[2]])
    tmp <- tempfile()
    dir.create(tmp)
    on.exit(unlink(tmp,recursive=TRUE))
    utils::untar(archive,files=reg$assay$member,exdir=tmp)
    path <- file.path(tmp,reg$assay$member)
    stopifnot(sha(path) == reg$assay$sha256)
    suppressPackageStartupMessages(loadNamespace("SummarizedExperiment"))
    env <- new.env(parent=baseenv())
    stopifnot(identical(load(path,envir=env),reg$assay$object))
    se <- env[[reg$assay$object]]
    mat <- SummarizedExperiment::assay(se,reg$assay$assay)
    md <- as.data.frame(SummarizedExperiment::colData(se))
    md[] <- lapply(md,as.character)
    stopifnot(is.integer(mat),!anyNA(mat),all(mat>=0L),identical(dim(mat),c(63193L,27L)),
              !anyDuplicated(md$run), !anyDuplicated(rownames(mat)), nrow(md)==ncol(mat))
    ids <- unique(md$sample)
    biological <- md[match(ids,md$sample),c("sample","patient","time","treatment","experiment")]
    columns <- lapply(ids,function(id) {
        ix <- which(md$sample==id)
        stopifnot(nrow(unique(md[ix,c("patient","time","treatment","experiment")]))==1L)
        totals <- rowSums(mat[,ix,drop=FALSE])
        stopifnot(all(totals<=.Machine$integer.max))
        as.integer(totals)
    })
    all_counts <- do.call(cbind,columns)
    dimnames(all_counts) <- list(rownames(mat),ids)
    stopifnot(sum(all_counts)==sum(mat), !anyDuplicated(biological[c("patient","time","treatment")]),
              identical(sort(unique(md$time)),c("24h","48h")), identical(sort(unique(md$treatment)),c("Control","DPN","OHT")))
    save_tsv <- function(x,path){
        con <- file(path,"wb")
        tryCatch(write.table(x,con,sep="\t",row.names=FALSE,quote=FALSE),finally=close(con))
    }
    save_tsv(md[c("run","experiment","sample","patient","time","treatment")],file.path(out,"source_runs.tsv"))
    grid <- expand.grid(patient=sort(unique(md$patient)), time=c("24h","48h"),treatment=c("Control","DPN","OHT"),stringsAsFactors=FALSE)
    grid$biological_sample <- mapply(function(p,t,c){
        hits <- biological$sample[biological$patient==p & biological$time==t & biological$treatment==c]
        if(length(hits)) hits[[1]] else ""
    },grid$patient,grid$time,grid$treatment,USE.NAMES=FALSE)
    grid$sequencing_runs <- vapply(grid$biological_sample,function(id) sum(md$sample==id),integer(1))
    save_tsv(grid,file.path(out,"observation_grid.tsv"))
    contrasts <- list()
    for (time in c("24h","48h")) for (pair in list(c("Control","DPN"),c("Control","OHT"),c("DPN","OHT"))){
        ref <- pair[[1L]]
        target <- pair[[2L]]
        pool <- biological[biological$time==time & biological$treatment %in% pair,]
        cross <- table(factor(pool$patient,levels=sort(unique(md$patient))), factor(pool$treatment,levels=pair))
        chosen <- rownames(cross)[rowSums(cross==1L)==2L]
        stopifnot(length(chosen)>=3L)
        included <- pool[pool$patient %in% chosen,]
        included <- included[order(included$patient,match(included$treatment,pair)),]
        id <- paste(time,tolower(target),"vs",tolower(ref),sep="-")
        dir <- file.path(out,id)
        dir.create(dir)
        values <- all_counts[,included$sample,drop=FALSE]
        counts <- data.frame(gene_id=rownames(values),values,check.names=FALSE)
        samples <- data.frame(sample_id=included$sample,subject_id=included$patient,condition=included$treatment)
        save_tsv(counts,file.path(dir,"counts.tsv"))
        save_tsv(samples,file.path(dir,"samples.tsv"))
        contrasts[[id]] <- list(time=time,reference=ref,target=target,patients=as.list(chosen),
                excluded_incomplete=as.list(setdiff(rownames(cross),chosen)),sample_ids=as.list(included$sample),
                raw_runs=sum(md$sample %in% included$sample),counts_sha256=sha(file.path(dir,"counts.tsv")),
                samples_sha256=sha(file.path(dir,"samples.tsv")))
    }
    summary <- list(accession=reg$accession,archive_sha256=reg$archive$sha256,assay_sha256=reg$assay$sha256,
               genes=nrow(mat),sequencing_runs=nrow(md),biological_samples=length(ids),
               source_runs_sha256=sha(file.path(out,"source_runs.tsv")),grid_sha256=sha(file.path(out,"observation_grid.tsv")),
               contrasts=contrasts)
    jsonlite::write_json(summary,file.path(out,"contrasts.json"),auto_unbox=TRUE,pretty=TRUE)
    cat(sprintf("Exported %d biological samples and six prespecified paired comparisons.\n",length(ids)))
}
main(commandArgs(trailingOnly=TRUE))
