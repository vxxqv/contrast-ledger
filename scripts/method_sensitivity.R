#!/usr/bin/env Rscript

script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
source(file.path(dirname(dirname(normalizePath(script_path))), "src", "fit_deseq2.R"))

fit_methods <- function(design_dir, destination) {
    if (file.exists(destination)) stop("Output directory already exists.")
    required <- c(edgeR = "5.0.0", limma = "4.0.0")
    for (name in names(required)) {
        if (as.character(packageVersion(name)) != required[[name]]) {
            stop("Install the registered sensitivity version of ", name, ".")
        }
    }
    design <- read_design(design_dir)
    matrix <- model.matrix(~ subject_id + condition, design$samples)
    coefficient <- match("conditiontarget", colnames(matrix))
    if (is.na(coefficient) || qr(matrix)$rank != ncol(matrix) || nrow(matrix) <= ncol(matrix)) {
        stop("The paired target coefficient must be estimable with residual degrees of freedom.")
    }
    keep <- rowSums(design$counts >= 10L) >= 2L
    if (sum(keep) < 3L) stop("Fewer than three features survived the shared count filter.")
    y <- edgeR::DGEList(counts = design$counts[keep, , drop = FALSE])
    y <- edgeR::normLibSizes(y, method = "TMM")
    y <- edgeR::estimateDisp(y, matrix)
    ql <- edgeR::glmQLFit(y, matrix)
    edge <- edgeR::topTags(edgeR::glmQLFTest(ql, coef = coefficient), n = Inf, sort.by = "none")$table
    transformed <- limma::voom(y, design = matrix, plot = FALSE)
    fit <- limma::eBayes(limma::lmFit(transformed, matrix))
    voom <- limma::topTable(fit, coef = coefficient, n = Inf, sort.by = "none", adjust.method = "BH")
    ids <- rownames(y)
    if (!identical(ids, rownames(edge)) || !identical(ids, rownames(voom))) stop("Feature mapping changed.")
    table <- data.frame(gene_id = ids, edger_log2fc = edge$logFC, edger_pvalue = edge$PValue,
                        edger_fdr = edge$FDR, voom_log2fc = voom$logFC,
                        voom_pvalue = voom$P.Value, voom_fdr = voom$adj.P.Val)
    metadata <- list(schema_version = 1L, contrast = list(reference = design$labels[1], target = design$labels[2]),
                     model = "~ subject_id + condition", rank = qr(matrix)$rank,
                     residual_df = nrow(matrix) - ncol(matrix), coefficient = colnames(matrix)[coefficient],
                     canonical_sha256 = design$canonical_sha256, raw_features = length(keep), retained = sum(keep),
                     count_filter = "count >= 10 in >= 2 samples", normalization = "TMM",
                     methods = c("edgeR quasi-likelihood F-test", "limma-voom empirical Bayes moderated t-test"),
                     p_adjustment = "Benjamini-Hochberg within method", software = as.list(required),
                     r_version = as.character(getRversion()))
    stage <- tempfile(pattern = ".methods-", tmpdir = dirname(destination))
    if (!dir.exists(dirname(destination))) dir.create(dirname(destination), recursive = TRUE)
    if (!dir.create(stage)) stop("Could not create working directory.")
    on.exit(unlink(stage, recursive = TRUE), add = TRUE)
    write_tsv(table, file.path(stage, "method_results.tsv"))
    write_tsv(data.frame(sample_id = rownames(y$samples), tmm_factor = y$samples$norm.factors,
                         effective_library_size = y$samples$lib.size * y$samples$norm.factors),
              file.path(stage, "normalization.tsv"))
    metadata$results_sha256 <- as.list(tools::sha256sum(file.path(stage, c("method_results.tsv", "normalization.tsv"))))
    names(metadata$results_sha256) <- c("method_results.tsv", "normalization.tsv")
    jsonlite::write_json(metadata, file.path(stage, "method_manifest.json"), pretty = TRUE, auto_unbox = TRUE)
    if (!file.rename(stage, destination)) stop("Could not publish completed sensitivity run.")
    message(sum(keep), " common features fitted under both sensitivity methods.")
}

if (sys.nframe() == 0L) {
    args <- commandArgs(TRUE)
    if (length(args) != 2L) stop("Usage: Rscript --vanilla scripts/method_sensitivity.R DESIGN_DIR OUTPUT_DIR")
    fit_methods(args[1L], args[2L])
}
