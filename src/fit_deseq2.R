#!/usr/bin/env Rscript

read_tsv <- function(path) {
    read.delim(path, check.names = FALSE, quote = "", comment.char = "", colClasses = "character",
               na.strings = character(), encoding = "UTF-8", fill = FALSE)
}

write_tsv <- function(table, path) {
    fields <- lapply(table, function(column) {
        values <- if (is.numeric(column)) sprintf("%.17g", column) else as.character(column)
        values[is.na(column)] <- "NA"
        enc2utf8(values)
    })
    header <- paste(names(table), collapse = "\t")
    lines <- do.call(paste, c(unname(fields), list(sep = "\t")))
    stream <- file(path, "wb")
    on.exit(close(stream))
    writeLines(c(header, lines), stream, useBytes = TRUE)
}

is_usable_id <- function(values) {
    !anyNA(values) && all(nzchar(values)) && identical(values, trimws(values)) && !anyDuplicated(values)
}

read_design <- function(design_dir) {
    audit <- jsonlite::read_json(file.path(design_dir, "design_audit.json"), simplifyVector = TRUE)
    if (!identical(audit$status, "accepted") || audit$schema_version != 1L || audit$issue_count != 0L) {
        stop("A passing design audit is required before fitting.", call. = FALSE)
    }
    paths <- setNames(file.path(design_dir, c("counts.tsv", "samples.tsv")), c("counts", "samples"))
    recorded <- vapply(names(paths), function(name) audit$canonical_inputs[[name]]$sha256,
                       character(1L), USE.NAMES = FALSE)
    before <- unname(tools::sha256sum(unname(paths)))
    if (anyNA(before) || !identical(before, recorded)) {
        stop("A canonical input failed SHA-256 verification against the design audit.", call. = FALSE)
    }
    canonical_md5 <- tools::md5sum(unname(paths))
    counts <- read_tsv(paths[["counts"]])
    samples <- read_tsv(paths[["samples"]])
    if (!identical(before, unname(tools::sha256sum(unname(paths))))) {
        stop("The canonical inputs changed while R was loading them.", call. = FALSE)
    }
    expected_columns <- c("sample_id", "subject_id", "condition")
    if (!identical(names(samples), expected_columns) ||
        ncol(counts) != nrow(samples) + 1L || !identical(names(counts)[[1L]], "gene_id") ||
        !identical(names(counts)[-1L], samples$sample_id) ||
        !identical(samples$sample_id, audit$sample_alignment$canonical_order) ||
        !is_usable_id(counts$gene_id) || !is_usable_id(samples$sample_id) ||
        anyNA(samples$subject_id) || !all(nzchar(samples$subject_id))) {
        stop("Canonical count columns, feature IDs or sample rows do not match the accepted design.", call. = FALSE)
    }
    values <- as.matrix(counts[-1L])
    if (!all(grepl("^[0-9]+$", values))) {
        stop("Canonical counts must be unsigned base-10 integers.", call. = FALSE)
    }
    numeric_values <- as.numeric(values)
    if (any(!is.finite(numeric_values)) || any(numeric_values > .Machine$integer.max)) {
        stop("Canonical counts are outside R's supported integer range.", call. = FALSE)
    }
    counts_matrix <- matrix(as.integer(numeric_values), nrow = nrow(counts), ncol = nrow(samples),
                            dimnames = list(counts$gene_id, samples$sample_id))
    if (any(colSums(counts_matrix) == 0)) stop("A sample has an empty library.", call. = FALSE)
    labels <- c(audit$contrast$reference, audit$contrast$target)
    if (length(labels) != 2L || !is_usable_id(labels)) {
        stop("Two distinct condition labels are required.", call. = FALSE)
    }
    observed_labels <- samples
    subject_levels <- unique(samples$subject_id)
    subject_names <- sprintf("subject_%04d", seq_along(subject_levels))
    samples$subject_id <- factor(samples$subject_id, levels = subject_levels, labels = subject_names)
    samples$condition <- factor(samples$condition, levels = labels, labels = c("reference", "target"))
    if (anyNA(samples$condition) || nlevels(samples$subject_id) < 2L ||
        !all(table(samples$subject_id, samples$condition) == 1L)) {
        stop("The R sample table must still contain exactly one sample per subject and condition.", call. = FALSE)
    }
    rownames(samples) <- samples$sample_id
    list(counts = counts_matrix, samples = samples, labels = labels,
         observed_labels = observed_labels,
         subject_levels = as.list(setNames(subject_levels, subject_names)),
         canonical_md5 = as.list(setNames(unname(canonical_md5), names(paths))),
         canonical_sha256 = as.list(setNames(before, names(paths))))
}

paired_pca <- function(dds, samples) {
    normalized <- log2(DESeq2::counts(dds, normalized = TRUE) + 1)
    variance <- apply(normalized, 1L, var)
    ranking <- order(-variance, rownames(normalized), method = "radix")
    genes <- head(ranking[variance[ranking] > 0], 500L)
    scores <- data.frame(sample_id = samples$sample_id, subject_id = as.character(samples$subject_id),
                         condition = as.character(samples$condition), PC1 = NA_real_, PC2 = NA_real_)
    variance_percent <- rep(NA_real_, 2L)
    if (length(genes) >= 2L) {
        fit <- prcomp(t(normalized[genes, , drop = FALSE]), center = TRUE, scale. = FALSE)
        if (length(fit$sdev) >= 2L && sum(fit$sdev^2) > 0) {
            # Fix each sign by making the largest magnitude loading positive.
            for (axis in seq_len(2L)) {
                anchor <- which.max(abs(fit$rotation[, axis]))
                scores[[paste0("PC", axis)]] <- fit$x[, axis] * sign(fit$rotation[anchor, axis])
            }
            variance_percent <- 100 * fit$sdev[1:2]^2 / sum(fit$sdev^2)
        }
    }
    list(scores = scores, features = length(genes), variance_percent = variance_percent)
}

write_pca_plot <- function(pca, path, labels) {
    coordinates <- pca$scores
    if (!all(is.finite(coordinates$PC1)) || !all(is.finite(coordinates$PC2)) ||
        !all(is.finite(pca$variance_percent)) || !capabilities("png")) return(NULL)
    grDevices::png(path, width = 950L, height = 560L, res = 130, bg = "white")
    on.exit(grDevices::dev.off())
    par(mar = c(4.2, 4.6, 1.6, 0.9), family = "sans", col.axis = "#35514B",
        col.lab = "#203C36", col = "#203C36", bty = "l")
    plot(coordinates$PC1, coordinates$PC2, type = "n", axes = FALSE,
         xlab = sprintf("PC1 (%.1f%%)", pca$variance_percent[[1L]]),
         ylab = sprintf("PC2 (%.1f%%)", pca$variance_percent[[2L]]))
    abline(v = axTicks(1), h = axTicks(2), col = "#E2EBE4", lwd = 0.8)
    axis(1, col = "#A4B6AF", col.ticks = "#A4B6AF")
    axis(2, col = "#A4B6AF", col.ticks = "#A4B6AF", las = 1)
    for (subject in unique(coordinates$subject_id)) {
        pair <- coordinates[coordinates$subject_id == subject, , drop = FALSE]
        segments(pair$PC1[[1L]], pair$PC2[[1L]], pair$PC1[[2L]], pair$PC2[[2L]],
                 col = "#9AB4A8", lwd = 1.6)
    }
    for (level in seq_along(labels)) {
        match <- coordinates$condition == labels[[level]]
        points(coordinates$PC1[match], coordinates$PC2[match], pch = 21, cex = 1.25,
               lwd = 1.6, col = "#12654F", bg = c("white", "#12654F")[[level]])
    }
    basename(path)
}

main <- function(args) {
    if (length(args) != 2L) {
        stop("Usage: Rscript --vanilla src/fit_deseq2.R DESIGN_DIR OUT_DIR", call. = FALSE)
    }
    options(digits = 17)
    start <- proc.time()
    out <- args[[2L]]
    if (file.exists(out)) stop("Output directory already exists: ", out, call. = FALSE)
    design <- read_design(args[[1L]])
    model <- ~ subject_id + condition
    model_matrix <- model.matrix(model, design$samples)
    rank <- qr(model_matrix)$rank
    residual_df <- nrow(model_matrix) - rank
    if (rank != ncol(model_matrix) || residual_df <= 0L) {
        stop("The paired design matrix lacks full rank or positive residual degrees of freedom.", call. = FALSE)
    }
    deseq_version <- as.character(packageVersion("DESeq2"))
    if (deseq_version != "1.54.0" || getRversion() < "4.6.0" || getRversion() >= "4.7.0") {
        stop("The v0.1 fit requires R 4.6 and DESeq2 1.54.0.", call. = FALSE)
    }
    suppressPackageStartupMessages(library(DESeq2))

    min_count <- 10L
    min_samples <- 2L
    alpha <- 0.05
    retained <- rowSums(design$counts >= min_count) >= min_samples
    if (sum(retained) < 3L) stop("Fewer than three genes passed the low-count filter.", call. = FALSE)
    dds <- DESeqDataSetFromMatrix(design$counts[retained, , drop = FALSE], design$samples, model)
    dds <- DESeq(dds, test = "Wald", fitType = "parametric", sfType = "ratio",
                 minReplicatesForReplace = Inf, parallel = FALSE, quiet = TRUE)
    contrast <- c("condition", design$labels[[2L]], design$labels[[1L]])
    engine_contrast <- c("condition", "target", "reference")
    cooks <- qf(0.99, rank, residual_df)
    result <- results(dds, contrast = engine_contrast, alpha = alpha, cooksCutoff = cooks,
                      independentFiltering = TRUE, pAdjustMethod = "BH", lfcThreshold = 0)
    genes <- as.data.frame(result)[order(rownames(result), method = "radix"), , drop = FALSE]
    genes <- data.frame(gene_id = rownames(genes), genes, check.names = FALSE)
    if (any(vapply(genes[-1L], function(values) any(is.infinite(values)), logical(1)))) {
        stop("The fitted result contains infinite values.", call. = FALSE)
    }
    qc <- data.frame(
        sample_id = design$samples$sample_id,
        subject_id = design$observed_labels$subject_id,
        condition = design$observed_labels$condition,
        raw_library_size = unname(colSums(design$counts)),
        retained_library_size = unname(colSums(counts(dds))),
        size_factor = unname(sizeFactors(dds))
    )
    pca <- paired_pca(dds, design$observed_labels)
    summary <- list(
        schema_version = 1L,
        status = "fitted",
        contrast = contrast,
        canonical_md5 = design$canonical_md5,
        canonical_sha256 = design$canonical_sha256,
        model = list(formula = "~ subject_id + condition", rank = rank,
                     matrix_columns = ncol(model_matrix), residual_df = residual_df,
                     coefficients = resultsNames(dds), engine_contrast = engine_contrast,
                     condition_levels = as.list(setNames(design$labels, c("reference", "target"))),
                     subject_levels = design$subject_levels),
        settings = list(
            count_filter = list(min_count = min_count, min_samples = min_samples),
            test = "Wald", normalization = "median of ratios",
            dispersion_requested = "parametric", dispersion_used = attr(dispersionFunction(dds), "fitType"),
            cooks_cutoff = cooks, independent_filtering = TRUE,
            p_adjustment = "BH", alpha = alpha, lfc_threshold = 0L,
            outlier_count_replacement = FALSE, shrinkage = FALSE
        ),
        feature_counts = list(raw = nrow(design$counts), retained = nrow(genes),
                              filtered = sum(!retained), missing_pvalue = sum(is.na(genes$pvalue)),
                              missing_padj = sum(is.na(genes$padj)),
                              padj_at_or_below_alpha = sum(genes$padj <= alpha, na.rm = TRUE)),
        pca = list(transform = "log2(size-factor-normalized counts + 1)",
                   features = pca$features, variance_percent = pca$variance_percent),
        runtime = list(r = as.character(getRversion()), platform = R.version$platform,
                       deseq2 = deseq_version,
                       bioconductor = if (requireNamespace("BiocVersion", quietly = TRUE))
                           as.character(packageVersion("BiocVersion")) else NULL,
                       elapsed_seconds = unname((proc.time() - start)[["elapsed"]]))
    )
    if (!dir.create(out, recursive = TRUE)) stop("Cannot create output directory: ", out, call. = FALSE)
    plot_path <- file.path(out, "pca_scores.png")
    summary$pca["image"] <- list(tryCatch(
        write_pca_plot(pca, plot_path, design$labels),
        error = function(problem) {
            unlink(plot_path)
            warning("PCA plot unavailable: ", conditionMessage(problem), call. = FALSE)
            NULL
        }
    ))
    write_tsv(genes, file.path(out, "de_results.tsv"))
    write_tsv(qc, file.path(out, "sample_qc.tsv"))
    write_tsv(pca$scores, file.path(out, "pca_scores.tsv"))
    jsonlite::write_json(summary, file.path(out, "fit_summary.json"), auto_unbox = TRUE,
                         na = "null", null = "null", digits = NA, pretty = TRUE)
    writeLines(capture.output(sessionInfo()), file.path(out, "session_info.txt"), useBytes = TRUE)
    cat(sprintf("Fitted %d of %d genes, rank %d, residual df %d, %s minus %s.\n",
                nrow(genes), nrow(design$counts), rank, residual_df, contrast[2L], contrast[3L]))
}

if (sys.nframe() == 0L) main(commandArgs(trailingOnly = TRUE))
