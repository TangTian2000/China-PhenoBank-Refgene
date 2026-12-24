#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Supply the analysis output directory")
base_dir <- normalizePath(args[1], mustWork = TRUE)
inputs <- Sys.getenv("WGBS_INPUT", unset = base_dir)
suppressPackageStartupMessages(library(GenomicRanges))
pre_dir <- file.path(
    inputs, "postqc_preimputation"
)

out_dir <- file.path(
    base_dir, "QC_results", "site_statistics"
)

site_dir <- file.path(
    out_dir, "site_stats"
)

dir.create(
    site_dir,
    recursive = TRUE,
    showWarnings = FALSE
)

n_samples <- 1008L

expected_postqc <- 18006145L
expected_final <- 15502416L
# Number of CpGs processed per block
block_size <- 2000L

# Sample SD can approach sqrt(0.5)
sd_breaks <- seq(
    0, 0.72, by = 0.005
)

# ============================================================
# 2. Common functions
# ============================================================

save_tsv <- function(dat, filename) {

    write.table(
        dat,
        file = file.path(out_dir, filename),
        sep = "\t",
        row.names = FALSE,
        quote = FALSE,
        na = "NA"
    )
}

atomic_rds <- function(object, filename) {

    tmp <- paste0(filename, ".tmp")

    saveRDS(
        object,
        file = tmp,
        compress = TRUE
    )

    if (file.exists(filename)) {
        file.remove(filename)
    }

    if (!file.rename(tmp, filename)) {
        stop("Failed to save: ", filename)
    }
}

find_chr_file <- function(chr) {

    files <- list.files(
        pre_dir,
        pattern = "\\.(rdata|rda)$",
        recursive = TRUE,
        full.names = TRUE,
        ignore.case = TRUE
    )

    wanted <- paste0(
        "Beta-chr", chr,
        "-formula-corrected.RData"
    )

    hit <- files[
        tolower(basename(files)) ==
            tolower(wanted)
    ]

    if (length(hit) != 1L) {

        stop(
            "Expected one file for chr",
            chr,
            ", found ", length(hit),
            "\nExpected: ", wanted
        )
    }

    hit
}

# ============================================================
# 3. Read a chromosome matrix
#
# Supports:
#   numeric matrix
#   numeric data.frame
#
# Rows: samples
# Columns: CpG positions
# ============================================================

read_chr_matrix <- function(file, chr) {

    env <- new.env(parent = baseenv())

    obj_names <- load(
        file,
        envir = env
    )

    cat(
        "Objects found: ",
        paste(obj_names, collapse = ", "),
        "\n",
        sep = ""
    )

    # Print object diagnostics
    for (nm in obj_names) {

        obj <- get(
            nm,
            envir = env,
            inherits = FALSE
        )

        d <- dim(obj)

        cat(
            "Object: ", nm,
            " | Class: ",
            paste(class(obj), collapse = ","),
            " | Dimensions: ",
            if (is.null(d)) "NULL"
            else paste(d, collapse = " x "),
            "\n",
            sep = ""
        )
    }

    # Accept both matrix and data.frame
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
                    nrow(obj) == n_samples

            },
            logical(1)
        )
    ]

    cat(
        "Candidate objects: ",
        paste(candidates, collapse = ", "),
        "\n",
        sep = ""
    )

    if (length(candidates) != 1L) {

        stop(
            "Cannot identify exactly one ",
            n_samples,
            "-row matrix/data.frame in chr",
            chr
        )
    }

    mat <- get(
        candidates[1],
        envir = env,
        inherits = FALSE
    )

    # Validate type using a small block
    probe <- as.matrix(
        mat[
            seq_len(min(5L, nrow(mat))),
            seq_len(min(5L, ncol(mat))),
            drop = FALSE
        ]
    )

    if (!is.numeric(probe)) {

        stop(
            "Non-numeric methylation data ",
            "in chr", chr
        )
    }

    if (ncol(mat) == 0L) {
        stop("Empty CpG matrix in chr", chr)
    }

    cat(
        "Selected object: ", candidates[1],
        "\nClass: ",
        paste(class(mat), collapse = ", "),
        "\nDimensions: ",
        nrow(mat), " x ", ncol(mat),
        "\n",
        sep = ""
    )

    return(mat)
}

# --------------------------------------------------------
# 4.1 Process all chromosomes
# --------------------------------------------------------

sample_file <- file.path(
    out_dir, "sample_ids.rds"
)

for (chr in 1:22) {

    outfile <- file.path(
        site_dir,
        sprintf("chr%02d_sites.rds", chr)
    )

    if (file.exists(outfile)) {

        cat(
            "[SKIP] chr", chr,
            " already completed\n",
            sep = ""
        )

        next
    }

    cat(
        "\n====================================\n",
        "Processing chr", chr, "\n",
        "====================================\n",
        sep = ""
    )

    file <- find_chr_file(chr)

    # Load matrix or data.frame
    mat <- read_chr_matrix(file, chr)

    ns <- ncol(mat)

    # ----------------------------------------------------
    # Validate sample IDs
    # ----------------------------------------------------

    ids <- rownames(mat)

    if (is.null(ids) ||
        anyNA(ids) ||
        anyDuplicated(ids)) {

        stop(
            "Invalid sample IDs in chr",
            chr
        )
    }

    if (file.exists(sample_file)) {

        expected_ids <- readRDS(sample_file)

        if (!setequal(ids, expected_ids)) {

            stop(
                "Sample IDs inconsistent ",
                "in chr", chr
            )
        }

    } else {

        atomic_rds(
            ids,
            sample_file
        )
    }

    # ----------------------------------------------------
    # Extract CpG positions
    # ----------------------------------------------------

    keys <- colnames(mat)

    expected_pattern <- paste0(
        "^chr", chr,
        ":[0-9]+:[0-9]+$"
    )

    if (is.null(keys) ||
        !all(grepl(expected_pattern, keys))) {

        stop(
            "Invalid CpG names in chr",
            chr,
            ". Expected chr:start:end"
        )
    }

    pos <- as.integer(
        sub(
            "^[^:]+:([0-9]+):[0-9]+$",
            "\\1",
            keys
        )
    )

    if (anyNA(pos) ||
        anyDuplicated(pos)) {

        stop(
            "Invalid or duplicated CpG ",
            "coordinates in chr", chr
        )
    }

    rm(keys)

    # ----------------------------------------------------
    # Initialize site-level statistics
    # ----------------------------------------------------

    n_obs <- integer(ns)

    site_sd <- rep(
        NA_real_,
        ns
    )

    # ----------------------------------------------------
    # Process CpG blocks
    # ----------------------------------------------------

    for (s in seq.int(
        1L,
        ns,
        by = block_size
    )) {

        e <- min(
            s + block_size - 1L,
            ns
        )

        ix <- s:e

        # IMPORTANT:
        # Convert only current block
        b <- as.matrix(
            mat[
                ,
                ix,
                drop = FALSE
            ]
        )

        if (!is.numeric(b)) {

            stop(
                "Non-numeric data in chr",
                chr,
                ", block ",
                s, "-", e
            )
        }

        # -----------------------------------------------
        # Valid observed beta values
        # -----------------------------------------------

        valid <- is.finite(b) &
                 b >= 0 &
                 b <= 1

        invalid_nonmissing <- (
            !is.na(b) & !valid
        )

        if (any(invalid_nonmissing)) {

            stop(
                "Invalid non-missing beta values ",
                "in chr", chr,
                ", block ", s, "-", e
            )
        }

        # -----------------------------------------------
        # Number of actually observed samples per CpG
        # -----------------------------------------------

        n <- colSums(valid)

        n_obs[ix] <- as.integer(n)

        # -----------------------------------------------
        # Methylation variance
        # -----------------------------------------------

        b[!valid] <- 0

        xsum <- colSums(b)

        x2sum <- colSums(b * b)

        v <- (
            x2sum -
            xsum^2 / pmax(n, 1)
        ) / pmax(n - 1, 1)

        sd_values <- sqrt(
            pmax(v, 0)
        )

        sd_values[n < 2] <- NA_real_

        site_sd[ix] <- sd_values

        # Release temporary variables
        rm(
            b, valid, invalid_nonmissing,
            n, xsum, x2sum, v, sd_values
        )

        if (
            (s - 1L) %% 200000L == 0L
        ) {

            cat(
                "chr", chr,
                ": ", e, "/", ns,
                " CpGs processed\n",
                sep = ""
            )
        }
    }

    # ----------------------------------------------------
    # Reconstruct final CpG set
    #
    # Missingness strictly <10%
    # ----------------------------------------------------

    missing_rate <- (
        n_samples - n_obs
    ) / n_samples

    is_final <- missing_rate < 0.10

    # Keep SD only for final CpGs
    site_sd[!is_final] <- NA_real_

    result <- list(
        chr = chr,
        pos = pos,
        n_obs = n_obs,
        is_final = is_final,
        sd = site_sd
    )

    # Save chromosome results
    atomic_rds(
        result,
        outfile
    )

    cat(
        "[DONE] chr", chr,
        " | Post-QC CpGs: ", ns,
        " | Final CpGs: ",
        sum(is_final),
        "\n",
        sep = ""
    )

    rm(
        mat, pos, n_obs,
        site_sd, missing_rate,
        is_final, result
    )

    invisible(gc())
}

# --------------------------------------------------------
# 4.2 Aggregate chromosome statistics
# --------------------------------------------------------

chr_rows <- vector("list", 22)

sd_counts <- numeric(
    length(sd_breaks) - 1L
)

for (chr in 1:22) {

    f <- file.path(
        site_dir,
        sprintf("chr%02d_sites.rds", chr)
    )

    if (!file.exists(f)) {
        stop("Missing site stats: chr", chr)
    }

    x <- readRDS(f)

    chr_rows[[chr]] <- data.frame(
        Chromosome = paste0("chr", chr),
        PostQC_CpGs = length(x$pos),
        Final_CpGs = sum(x$is_final)
    )

    # Final CpG SD distribution
    vals <- x$sd[x$is_final]

    vals <- vals[
        is.finite(vals)
    ]

    if (length(vals) > 0L) {

        sd_counts <- sd_counts + hist(
            vals,
            breaks = sd_breaks,
            plot = FALSE,
            include.lowest = TRUE
        )$counts
    }

    rm(x, vals)

    invisible(gc())
}

chr_df <- do.call(
    rbind,
    chr_rows
)

# --------------------------------------------------------
# 4.3 Validate site counts
# --------------------------------------------------------

total_postqc <- sum(
    chr_df$PostQC_CpGs
)

total_final <- sum(
    chr_df$Final_CpGs
)

cat(
    "\nTotal Post-QC CpGs: ",
    total_postqc,
    "\nTotal final CpGs: ",
    total_final,
    "\n",
    sep = ""
)

if (total_postqc != expected_postqc) {

    stop(
        "Post-QC CpG count mismatch: ",
        total_postqc,
        " vs ", expected_postqc
    )
}

if (total_final != expected_final) {

    stop(
        "Final CpG count mismatch: ",
        total_final,
        " vs ", expected_final,
        "\nCheck the missingness filtering rule."
    )
}

# SD distribution
# --------------------------------------------------------

sd_df <- data.frame(
    SD_Midpoint = head(
        sd_breaks, -1
    ) + 0.0025,
    CpG_Count = sd_counts
)

sd_df$Percentage <- 100 *
    sd_df$CpG_Count /
    sum(sd_df$CpG_Count)

save_tsv(
    sd_df,
    "CpG_SD_distribution.tsv"
)

cat("\nSite statistics completed.\n")
