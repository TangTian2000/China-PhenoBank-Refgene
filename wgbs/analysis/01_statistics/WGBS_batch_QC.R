#!/usr/bin/env Rscript
# Study batch QC. Keep the output private: rows include IDs and source paths.
suppressPackageStartupMessages({
    library(GenomicRanges)
})

# ============================================================
# Input and output directories
# ============================================================

args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% 2:3) {
    stop("Usage: Rscript WGBS_batch_QC.R RAW_DIR QC_RESULTS [MAX_SAMPLES]")
}
input_dir <- normalizePath(args[1], mustWork = TRUE)
output_dir <- args[2]

sample_dir <- file.path(output_dir, "per_sample")

dir.create(sample_dir, recursive = TRUE, showWarnings = FALSE)

# Inclusive read-depth thresholds
thresholds <- c(1, 5, 10, 20, 30)

# ============================================================
# Find the per-sample RData files
# ============================================================

files <- list.files(
    input_dir,
    pattern = "\\.(rdata|rda)$",
    full.names = TRUE,
    recursive = TRUE,
    ignore.case = TRUE
)

files <- sort(normalizePath(files, mustWork = TRUE))

cat("Total WGBS files:", length(files), "\n")

if (length(files) == 0) {
    stop("No RData files found!")
}

# Encode relative paths to distinguish files in nested directories.
base_dir <- normalizePath(input_dir, mustWork = TRUE)

relative_files <- substring(
    files,
    nchar(base_dir) + 2L
)

sample_ids <- sub(
    "\\.(rdata|rda)$",
    "",
    relative_files,
    ignore.case = TRUE
)

sample_ids <- gsub("[/\\\\]", "__", sample_ids)

if (anyDuplicated(sample_ids)) {
    stop("Duplicate sample IDs detected!")
}

# ============================================================
# Initialize a sample record
# ============================================================

empty_result <- function(sample_id, file_path) {

    result <- data.frame(
        Sample_ID = sample_id,
        File = file_path,
        Status = "ERROR",
        Error_Message = "",
        Total_CpGs = NA_real_,
        Valid_CpGs = NA_real_,
        Invalid_CpGs = NA_real_,
        stringsAsFactors = FALSE
    )

    for (k in thresholds) {
        result[[paste0("CpGs_ge_", k, "x")]] <- NA_real_
        result[[paste0("Pct_ge_", k, "x")]] <- NA_real_
    }

    return(result)
}

# ============================================================
# Calculate coverage for one sample
# ============================================================

process_sample <- function(file, sample_id) {

    result <- empty_result(sample_id, file)

    # Use an isolated environment for each file.
    env <- new.env(parent = baseenv())

    loaded_objects <- load(file, envir = env)

    if (!"mgr" %in% loaded_objects) {
        stop("Object 'mgr' not found in RData file")
    }

    gr <- get("mgr", envir = env)

    if (!methods::is(gr, "GRanges")) {
        stop("Object 'mgr' is not GRanges")
    }

    required_cols <- c("methyCount", "readCount")

    if (!all(required_cols %in% names(mcols(gr)))) {
        stop("Missing methyCount or readCount")
    }

    # --------------------------------------------------------
    # Extract methylated and total read counts
    # --------------------------------------------------------

    meth <- mcols(gr)[["methyCount"]]
    depth <- mcols(gr)[["readCount"]]

    total_cpg <- length(gr)

    if (length(meth) != total_cpg ||
        length(depth) != total_cpg) {
        stop("Metadata length mismatch")
    }

    # --------------------------------------------------------
    # Validate counts before applying depth thresholds
    # --------------------------------------------------------

    valid <- is.finite(meth) &
             is.finite(depth) &
             meth >= 0 &
             depth >= 0 &
             meth <= depth

    n_valid <- sum(valid)
    n_invalid <- total_cpg - n_valid

    if (n_valid == 0) {
        stop("No valid CpG records")
    }

    # --------------------------------------------------------
    # Count valid calls at each threshold using all recorded sites as the denominator.
    # --------------------------------------------------------

    for (k in thresholds) {

        n_cpg <- sum(valid & depth >= k)

        result[[paste0("CpGs_ge_", k, "x")]] <- n_cpg

        result[[paste0("Pct_ge_", k, "x")]] <-
            round(n_cpg / total_cpg * 100, 4)
    }

    result$Status <- "OK"
    result$Error_Message <- ""

    result$Total_CpGs <- total_cpg
    result$Valid_CpGs <- n_valid
    result$Invalid_CpGs <- n_invalid
    return(result)
}

# ============================================================
# Process the cohort
# ============================================================

# Limit the run to the first N samples when requested.
if (length(args) == 3L) {

    max_samples <- as.integer(args[3])

    if (is.na(max_samples) || max_samples < 1) {
        stop("MAX_SAMPLES must be a positive integer")
    }

    files <- head(files, max_samples)
    sample_ids <- head(sample_ids, max_samples)
}

for (i in seq_along(files)) {

    file <- files[i]
    sample_id <- sample_ids[i]

    result_file <- file.path(
        sample_dir,
        paste0(sample_id, ".tsv")
    )

    # --------------------------------------------------------
    # Reuse a completed record only if its source file has not changed since processing.
    # --------------------------------------------------------

    if (file.exists(result_file) && file.mtime(result_file) >= file.mtime(file)) {

        old_result <- tryCatch(
            read.delim(result_file, check.names = FALSE, colClasses = "character"),
            error = function(e) NULL
        )

        if (!is.null(old_result) &&
            nrow(old_result) == 1 &&
            "Status" %in% names(old_result) &&
            "File" %in% names(old_result) &&
            identical(old_result$Status[1], "OK") &&
            identical(old_result$File[1], file)) {

            cat("[SKIP]", sample_id, "\n")
            next
        }
    }

    cat(
        "\n[", i, "/", length(files), "] ",
        sample_id, "\n",
        sep = ""
    )

    start_time <- Sys.time()

    # --------------------------------------------------------
    # Record individual failures and continue with the remaining samples.
    # --------------------------------------------------------

    result <- tryCatch(

        process_sample(file, sample_id),

        error = function(e) {

            cat(
                "[ERROR]",
                sample_id,
                conditionMessage(e),
                "\n"
            )

            failed <- empty_result(sample_id, file)

            failed$Error_Message <- gsub(
                "[\r\n\t]+",
                " ",
                conditionMessage(e)
            )

            failed
        }
    )

    # --------------------------------------------------------
    # Write to a temporary file before renaming it.
    # --------------------------------------------------------

    temp_file <- tempfile(
        pattern = paste0(sample_id, "_"),
        tmpdir = sample_dir
    )

    write.table(
        result,
        file = temp_file,
        sep = "\t",
        row.names = FALSE,
        quote = TRUE,
        na = "NA"
    )

    if (!file.rename(temp_file, result_file)) {
        stop("Failed to save: ", result_file)
    }

    elapsed <- as.numeric(
        difftime(Sys.time(), start_time, units = "secs")
    )

    cat(
        "[DONE]", sample_id,
        "| Status:", result$Status,
        "| Time:", round(elapsed, 1), "sec\n"
    )

    # --------------------------------------------------------
    # Release sample data
    # --------------------------------------------------------

    rm(result)
    invisible(gc())
}

# ============================================================
# Combine the selected samples
# ============================================================

cat("\nCombining QC results...\n")

# Only include samples selected in this invocation, including test runs.
result_files <- file.path(sample_dir, paste0(sample_ids, ".tsv"))

qc_list <- lapply(result_files, function(f) {
    read.delim(
        f,
        header = TRUE,
        colClasses = c(Sample_ID = "character"),
        sep = "\t",
        check.names = FALSE,
        stringsAsFactors = FALSE
    )
})

qc_summary <- do.call(rbind, qc_list)

row.names(qc_summary) <- NULL

summary_file <- file.path(
    output_dir,
    "WGBS_QC_summary.tsv"
)

write.table(
    qc_summary,
    file = summary_file,
    sep = "\t",
    row.names = FALSE,
    quote = FALSE,
    na = "NA"
)

# ============================================================
# Report the number of successful and failed samples
# ============================================================

cat("\n=====================================\n")
cat("WGBS QC completed\n")
cat("=====================================\n")

cat("Total results:", nrow(qc_summary), "\n")

cat(
    "Successful:",
    sum(qc_summary$Status == "OK"),
    "\n"
)

cat(
    "Failed:",
    sum(qc_summary$Status != "OK"),
    "\n"
)

cat("Output:", summary_file, "\n")

if (any(qc_summary$Status != "OK")) {
    stop("Inspect failed samples in WGBS_QC_summary.tsv before continuing")
}
