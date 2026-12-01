#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (!length(args) || length(args) > 2L || (length(args) == 2L && args[[2L]] != "--sensitivity")) {
    stop("Usage: Rscript --vanilla scripts/install_r_deps.R LIBRARY_DIR [--sensitivity]", call. = FALSE)
}
if (getRversion() < "4.6.0" || getRversion() >= "4.7.0") {
    stop("Use R 4.6 for the Bioconductor 3.24 analysis environment.", call. = FALSE)
}
library_dir <- args[[1L]]
if (!dir.exists(library_dir) && !dir.create(library_dir, recursive = TRUE)) {
    stop("Cannot create the requested package library.", call. = FALSE)
}
library_dir <- normalizePath(library_dir, winslash = "/", mustWork = TRUE)
system_dirs <- c(.Library, .Library.site)
system_dirs <- system_dirs[dir.exists(system_dirs)]
if (library_dir %in% normalizePath(system_dirs, winslash = "/", mustWork = TRUE)) {
    stop("Choose a separate project library, for example .cache/r-lib.", call. = FALSE)
}
.libPaths(library_dir, include.site = FALSE)
expected <- c(BiocVersion = "3.24.0", DESeq2 = "1.54.0", jsonlite = "2.0.0")
if (length(args) == 2L) {
    expected <- c(expected, edgeR = "5.0.0", limma = "4.0.0", statmod = "1.5.2")
}
installed <- installed.packages(lib.loc = library_dir)
missing <- setdiff(names(expected), installed[, "Package"])
present <- intersect(names(expected), installed[, "Package"])
if (length(present) && any(installed[present, "Version"] != expected[present])) {
    stop("Package versions differ from the lock. Choose a fresh project library.", call. = FALSE)
}
if (length(missing)) {
    options(timeout = 120, Ncpus = 2L)
    repositories <- c(
        BioCsoft = "https://bioconductor.org/packages/3.24/bioc",
        CRAN = "https://cloud.r-project.org"
    )
    install.packages(missing, lib = library_dir, repos = repositories, type = .Platform$pkgType, dependencies = NA)
}
for (package in names(expected)) {
    actual <- as.character(packageVersion(package, lib.loc = library_dir))
    if (actual != expected[[package]] || !requireNamespace(package, quietly = TRUE, lib.loc = library_dir)) {
        stop(package, " failed the installed-version or load check.", call. = FALSE)
    }
    cat(package, actual, "\n")
}
cat("Project R library", library_dir, "\n")
