#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Supply the analysis output directory")
base <- normalizePath(args[1], mustWork = TRUE)
inputs <- Sys.getenv("WGBS_INPUT", unset = base)
preimp_dir <- file.path(inputs, "postqc_preimputation")
qc_dir <- file.path(base, "QC_results")
output_dir <- file.path(qc_dir, "02_quality_control")

dir.create(
    output_dir,
    recursive = TRUE,
    showWarnings = FALSE
)

raw_qc_file <- file.path(
    qc_dir, "WGBS_QC_summary.tsv"
)

checkpoint_file <- file.path(
    output_dir, "postQC_checkpoint.rds"
)

# ============================================================
# Study parameters
# ============================================================

expected_samples <- 1008L

expected_postqc_cpg <- 18006145

depth_thresholds <- c(1, 5, 10, 20, 30)

# Process 5,000 CpGs at a time.
block_size <- 5000L

missing_labels <- c(
    "0%",
    "(0,1%]",
    "(1,5%]",
    "(5,10%]",
    "(10,25%]",
    ">25%"
)

# ============================================================
# Locate the 22 pre-imputation chromosome matrices.
# ============================================================

all_files <- list.files(
    preimp_dir,
    pattern = "\\.(rdata|rda)$",
    full.names = TRUE,
    recursive = TRUE,
    ignore.case = TRUE
)

if (length(all_files) == 0) {
    stop("No RData files found in: ", preimp_dir)
}

chr_order <- c(22L, 1:21)

chr_files <- character(length(chr_order))

for (i in seq_along(chr_order)) {

    chr <- chr_order[i]

    expected_name <- paste0(
        "Beta-chr", chr,
        "-formula-corrected.RData"
    )

    matches <- all_files[
        tolower(basename(all_files)) ==
            tolower(expected_name)
    ]

    if (length(matches) != 1L) {

        stop(
            "Expected exactly one file for chr",
            chr,
            ", found: ",
            length(matches),
            "\nExpected filename: ",
            expected_name
        )
    }

    chr_files[i] <- matches
}

cat("\nChromosome files found:\n")

print(data.frame(
    Chromosome = paste0("chr", chr_order),
    File = chr_files
))

# ============================================================
# Read the raw CpG coverage summary.
# ============================================================

if (!file.exists(raw_qc_file)) {
    stop("Cannot find: ", raw_qc_file)
}

raw_all <- read.delim(
    raw_qc_file,
    colClasses = c(Sample_ID = "character"),
    sep = "\t",
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE
)

raw <- raw_all[
    !is.na(raw_all$Status) &
        raw_all$Status == "OK",
    ,
    drop = FALSE
]

cat("\nRaw QC samples:", nrow(raw), "\n")

if (nrow(raw) == 0) {
    stop("No successful raw QC samples")
}

if (anyDuplicated(raw$Sample_ID)) {
    stop("Duplicate Sample_ID in raw QC results")
}

pct_cols <- paste0(
    "Pct_ge_", depth_thresholds, "x"
)

required_cols <- c(
    "Sample_ID",
    pct_cols
)

missing_cols <- setdiff(
    required_cols,
    colnames(raw)
)

if (length(missing_cols) > 0) {
    stop(
        "Missing columns: ",
        paste(missing_cols, collapse = ", ")
    )
}

for (nm in setdiff(required_cols, "Sample_ID")) {
    raw[[nm]] <- as.numeric(raw[[nm]])
}

# ============================================================
# Initialize sample and site counts.
# ============================================================

initialize_state <- function() {

    list(
        sample_ids = NULL,
        valid_count = NULL,

        total_sites = 0,

        missing_bins = setNames(
            numeric(length(missing_labels)),
            missing_labels
        ),

        invalid_values = 0,

        processed_chr = integer(0),

        source_files = chr_files
    )
}

if (file.exists(checkpoint_file)) {

    cat("\nLoading existing checkpoint...\n")

    state <- readRDS(checkpoint_file)

    if (!identical(state$source_files, chr_files)) {
        stop(
            "Source files changed since checkpoint. ",
            "Check or delete the old checkpoint."
        )
    }

} else {

    state <- initialize_state()
}

# ============================================================
# Process the chromosome matrices.
# ============================================================

for (i in seq_along(chr_order)) {

    chr <- chr_order[i]

    if (chr %in% state$processed_chr) {

        cat("[SKIP] chr", chr, "\n", sep = "")
        next
    }

    file <- chr_files[i]

    cat("\n====================================\n")
    cat("Processing chr", chr, "\n", sep = "")
    cat("====================================\n")

    # --------------------------------------------------------
    # Load the chromosome data.
    # --------------------------------------------------------

    env <- new.env(parent = baseenv())

    obj_names <- load(file, envir = env)

    cat(
        "Loaded objects:",
        paste(obj_names, collapse = ", "),
        "\n"
    )

    # Select the matrix with one row per participant.
    candidates <- obj_names[
        vapply(
            obj_names,
            function(nm) {

                obj <- get(
                    nm,
                    envir = env,
                    inherits = FALSE
                )

                (is.matrix(obj) ||
                 is.data.frame(obj)) &&
                    nrow(obj) == expected_samples
            },
            logical(1)
        )
    ]

    if (length(candidates) != 1L) {

        stop(
            "Cannot identify one matrix with ",
            expected_samples,
            " rows in chr",
            chr,
            ". Objects: ",
            paste(obj_names, collapse = ", ")
        )
    }

    mat <- get(
        candidates[1],
        envir = env,
        inherits = FALSE
    )

    cat("Matrix class:", class(mat), "\n")
    cat(
        "Dimensions:",
        nrow(mat), "x", ncol(mat), "\n"
    )

    if (!is.numeric(mat) && is.matrix(mat)) {
        stop("Non-numeric matrix in chr", chr)
    }

    ids <- rownames(mat)

    if (is.null(ids) ||
        anyNA(ids) ||
        anyDuplicated(ids)) {

        stop("Invalid sample IDs in chr", chr)
    }

    # --------------------------------------------------------
    # Align sample order across chromosomes.
    # --------------------------------------------------------

    if (is.null(state$sample_ids)) {

        state$sample_ids <- ids

        state$valid_count <- numeric(
            expected_samples
        )

    } else {

        if (!setequal(ids, state$sample_ids)) {
            stop(
                "Sample IDs inconsistent in chr",
                chr
            )
        }
    }

    row_idx <- match(state$sample_ids, ids)

    n_samples <- nrow(mat)
    n_sites <- ncol(mat)

    # --------------------------------------------------------
    # Process CpGs in blocks.
    # --------------------------------------------------------

    starts <- seq.int(
        1L,
        n_sites,
        by = block_size
    )

    for (j in seq_along(starts)) {

        s <- starts[j]

        e <- min(
            s + block_size - 1L,
            n_sites
        )

        block <- mat[
            row_idx,
            s:e,
            drop = FALSE
        ]

        if (is.data.frame(block)) {
            block <- as.matrix(block)
        }

        if (!is.numeric(block)) {
            stop(
                "Non-numeric data in chr",
                chr, " block ", j
            )
        }

        # Valid beta values must be finite and within [0, 1].
        valid <- is.finite(block) &
                 block >= 0 &
                 block <= 1

        # ----------------------------------------------------
        # Count observations per sample.
        # ----------------------------------------------------

        state$valid_count <-
            state$valid_count +
            rowSums(valid)

        # ----------------------------------------------------
        # Calculate the missing percentage at each site.
        # ----------------------------------------------------

        missing_pct <- (
            n_samples - colSums(valid)
        ) / n_samples * 100

        counts <- c(
            sum(missing_pct == 0),

            sum(
                missing_pct > 0 &
                missing_pct <= 1
            ),

            sum(
                missing_pct > 1 &
                missing_pct <= 5
            ),

            sum(
                missing_pct > 5 &
                missing_pct <= 10
            ),

            sum(
                missing_pct > 10 &
                missing_pct <= 25
            ),

            sum(missing_pct > 25)
        )

        state$missing_bins <-
            state$missing_bins + counts

        state$invalid_values <-
            state$invalid_values +
            sum(!is.na(block) & !valid)

        rm(
            block, valid,
            missing_pct
        )

        if (j %% 100 == 0) {

            cat(
                "chr", chr, ": ",
                e, "/", n_sites,
                " sites processed\n",
                sep = ""
            )
        }
    }

    # --------------------------------------------------------
    # Mark this chromosome as complete.
    # --------------------------------------------------------

    state$total_sites <-
        state$total_sites + n_sites

    state$processed_chr <- c(
        state$processed_chr,
        chr
    )

    # Write a checkpoint before replacing the previous one.
    tmp <- paste0(checkpoint_file, ".tmp")

    saveRDS(
        state,
        tmp,
        compress = FALSE
    )

    if (!file.rename(tmp, checkpoint_file)) {
        stop("Checkpoint save failed")
    }

    cat(
        "[DONE] chr", chr,
        " | Accumulated CpGs: ",
        state$total_sites,
        "\n",
        sep = ""
    )

    rm(mat, env)

    invisible(gc())
}

# ============================================================
# Check the completed cohort.
# ============================================================

if (length(unique(state$processed_chr)) != 22L) {
    stop("Incomplete chromosome processing")
}

cat("\nPost-QC CpGs:", state$total_sites, "\n")

if (state$total_sites != expected_postqc_cpg) {

    warning(
        "Expected ", expected_postqc_cpg,
        " CpGs, observed ", state$total_sites
    )
}

if (state$missing_bins[">25%"] > 0) {

    warning(
        "Some CpGs have missingness >25%. ",
        "Check the filtering procedure."
    )
}

cat(
    "Invalid non-missing beta observations:",
    state$invalid_values,
    "\n"
)

# ============================================================
# Export sample completeness.
# ============================================================

postqc <- data.frame(
    Sample_ID = state$sample_ids,

    Total_QC_CpGs = state$total_sites,

    Valid_CpGs = state$valid_count,

    Missing_CpGs = state$total_sites -
                   state$valid_count,

    Completeness_Pct = 100 *
        state$valid_count / state$total_sites,

    stringsAsFactors = FALSE
)

write.table(
    postqc,
    file = file.path(
        output_dir, "PostQC_sample_summary.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# Export the site missingness distribution.
missing_df <- data.frame(
    Missingness_Group = missing_labels,

    CpG_Count = as.numeric(
        state$missing_bins
    )
)

missing_df$Percentage <- 100 *
    missing_df$CpG_Count /
    state$total_sites

missing_df$Missingness_Group <- factor(
    missing_df$Missingness_Group,
    levels = missing_labels
)

write.table(
    missing_df,
    file = file.path(
        output_dir,
        "PostQC_site_missingness_bins.tsv"
    ),
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
)

if (!setequal(postqc$Sample_ID, raw$Sample_ID)) stop("Raw and post-QC sample IDs differ")
