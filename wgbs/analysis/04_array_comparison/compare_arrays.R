#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(IRanges))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L || !args[1] %in% c("prepare", "tables", "all"))
    stop("Usage: Rscript compare_arrays.R prepare|tables|all OUTPUT")
mode <- args[1]
base <- normalizePath(args[2], mustWork = TRUE)
inputs <- Sys.getenv("WGBS_INPUT", unset = base)
n_samples <- 1008L
expected_final <- 15502416L
chromosomes <- paste0("chr", 1:22)
block_size <- 2000L

# Histogram width = 0.02 beta units for both groups.
beta_bin_width <- 0.02
beta_bin_edges <- seq(0, 1, by = beta_bin_width)
beta_bin_edges[length(beta_bin_edges)] <- 1 + 1e-10
pre_dir <- file.path(inputs, "postqc_preimputation")
site_dir <- file.path(base, "QC_results", "site_statistics", "site_stats")
array_dir <- file.path(base, "annotations", "arrays")
root <- file.path(base, "QC_results", "04_array_comparison")
mean_dir <- file.path(root, "observed_site_mean_beta_by_chr")
table_dir <- file.path(base, "tables", "04_array_comparison")
find_mean_cache <- function(ci) file.path(mean_dir, sprintf("chr%02d_mean_beta.rds", ci))

save_tsv <- function(x, file) {
    write.table(x, file = file, sep = "\t", quote = FALSE,
                row.names = FALSE, na = "NA")
}

load_site <- function(ci) {
    f <- file.path(site_dir, sprintf("chr%02d_sites.rds", ci))
    if (!file.exists(f)) stop("Missing precomputed site_statistics stats: ", f)
    site <- readRDS(f)
    needed <- c("pos", "n_obs", "is_final")
    if (!all(needed %in% names(site))) stop("Invalid site structure: ", f)
    if (length(unique(lengths(site[needed]))) != 1L) stop("Mismatched site vectors: ", f)
    if (anyNA(site$is_final) || anyNA(site$pos) || anyNA(site$n_obs)) {
        stop("NA in reference positions / n_obs / is_final: ", f)
    }
    site
}

find_pre_chr <- function(ci, available_files) {
    wanted <- sprintf("Beta-chr%d-formula-corrected.RData", ci)
    hits <- available_files[tolower(basename(available_files)) == tolower(wanted)]
    if (length(hits) != 1L) stop("Expected one chromosome RData for ", wanted,
                                "; found ", length(hits))
    hits
}
# ----- Stage 1. Compute per-CpG observed methylation LEVEL (beta) ------------
if (mode %in% c("prepare", "all")) {
    if (!dir.exists(pre_dir)) stop("Missing postqc_preimputation directory: ", pre_dir)
    input_files <- list.files(pre_dir, pattern = "\\.(RData|rdata|rda)$",
                              recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
    dir.create(mean_dir, recursive = TRUE, showWarnings = FALSE)
    sample_id_file <- file.path(base, "QC_results", "site_statistics", "sample_ids.rds")
    expected_ids <- if (file.exists(sample_id_file)) readRDS(sample_id_file) else NULL

    for (ci in 1:22) {
        chrom <- chromosomes[ci]
        target <- file.path(mean_dir, sprintf("chr%02d_mean_beta.rds", ci))
        cache_to_check <- find_mean_cache(ci)
        site <- load_site(ci)
        keep <- which(site$is_final)
        if (length(keep) == 0L) stop("No final CpGs in ", chrom)

        if (file.exists(cache_to_check)) {
            saved <- readRDS(cache_to_check)
            if (!identical(saved$pos, site$pos[keep]) ||
                !identical(as.integer(saved$n_obs), as.integer(site$n_obs[keep])) ||
                length(saved$mean_beta) != length(keep) ||
                any(!is.finite(saved$mean_beta))) {
                stop("Existing cache does not match current site stats: ", cache_to_check,
                     ". Inspect the cache and chromosome data before proceeding.")
            }
            cat("[SKIP VALIDATED] ", chrom, " mean-beta cache\n", sep = "")
            next
        }

        input <- find_pre_chr(ci, input_files)
        cat("[PREPARE] ", chrom, " loading: ", input, "\n", sep = "")
        env <- new.env(parent = baseenv())
        object_names <- load(input, envir = env)
        candidates <- object_names[vapply(object_names, function(nm) {
            ob <- get(nm, envir = env, inherits = FALSE)
            (is.matrix(ob) || is.data.frame(ob)) && nrow(ob) == n_samples
        }, logical(1))]
        if (length(candidates) != 1L) stop("Cannot identify one 1008-row matrix in ", input)
        mat <- get(candidates[1], envir = env, inherits = FALSE)
        if (ncol(mat) != length(site$pos)) stop("CpG count differs for ", chrom)

        ids <- rownames(mat)
        if (is.null(ids) || anyNA(ids) || anyDuplicated(ids)) stop("Invalid sample IDs: ", chrom)
        if (!is.null(expected_ids) && !setequal(ids, expected_ids)) {
            stop("Sample IDs differ from original site stats: ", chrom)
        }
        keys <- colnames(mat)
        pattern <- paste0("^", chrom, ":[0-9]+:[0-9]+$")
        if (is.null(keys) || !all(grepl(pattern, keys))) {
            stop("Invalid CpG keys, expected chr:start:end in ", chrom)
        }
        mat_pos <- as.integer(sub("^[^:]+:([0-9]+):[0-9]+$", "\\1", keys))
        if (!identical(mat_pos, as.integer(site$pos))) {
            stop("CpG order/coordinates differ between RData and chrXX_sites.rds: ", chrom)
        }
        rm(keys, mat_pos)

        n_final <- length(keep)
        observed_mean <- numeric(n_final)
        for (s in seq.int(1L, n_final, by = block_size)) {
            e <- min(s + block_size - 1L, n_final)
            ix <- s:e
            block <- as.matrix(mat[, keep[ix], drop = FALSE])
            if (!is.numeric(block)) stop("Non-numeric beta data in ", chrom)
            valid <- is.finite(block) & block >= 0 & block <= 1
            if (any(!is.na(block) & !valid)) stop("Invalid non-NA beta values: ", chrom)
            n <- colSums(valid)
            expected_n <- site$n_obs[keep[ix]]
            if (!identical(as.integer(n), as.integer(expected_n))) {
                stop("Real observation counts differ from site stats: ", chrom,
                     " CpG block ", s, "-", e)
            }
            block[!valid] <- 0
            observed_mean[ix] <- colSums(block) / n
            rm(block, valid, n)
        }
        if (any(!is.finite(observed_mean)) || any(observed_mean < 0 | observed_mean > 1)) {
            stop("Invalid mean beta calculated: ", chrom)
        }
        result <- list(chr = chrom, pos = site$pos[keep],
                       n_obs = as.integer(site$n_obs[keep]), mean_beta = observed_mean)
        temp <- tempfile(pattern = paste0("chr", ci, "_"), tmpdir = mean_dir)
        saveRDS(result, temp, compress = TRUE)
        if (!file.rename(temp, target)) stop("Could not save: ", target)
        cat("[DONE] ", chrom, " final CpGs=", format(n_final, big.mark = ","), "\n", sep = "")
        rm(env, mat, result, observed_mean, site, keep)
        invisible(gc())
    }
    cat("Observed mean-beta cache prepared successfully.\n")
}

if (mode == "prepare") quit(save = "no", status = 0L)

array_files <- c("450K" = "450K.hg38.tsv", "EPIC v2" = "EPICv2.hg38.tsv")
read_array <- function(fname) {
    path <- file.path(array_dir, fname)
    if (!file.exists(path)) stop("Missing hg38 array file: ", path)
    a <- read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
    if (!all(c("chr", "pos") %in% names(a))) stop("Require chr and pos in ", path)
    a <- a[, c("chr", "pos"), drop = FALSE]
    a$chr <- as.character(a$chr)
    a$pos <- suppressWarnings(as.integer(a$pos))
    if (anyNA(a$pos)) stop("Invalid array CpG coordinates in: ", path)
    a <- unique(a[a$chr %in% chromosomes & a$pos > 0L, , drop = FALSE])
    if (!nrow(a)) stop("Empty array annotations: ", path)
    a
}
arrays <- lapply(array_files, read_array)
arrays[["2-array union"]] <- unique(do.call(rbind, arrays))
array_chr <- lapply(arrays, function(a) {
    z <- split(a$pos, factor(a$chr, levels = chromosomes), drop = FALSE)
    names(z) <- chromosomes
    z
})

intersection_names <- c("WGBS only", "450K only", "EPIC v2 only",
                "WGBS & 450K only", "WGBS & EPIC v2 only",
                "450K & EPIC v2 only", "All three")
group_names <- c("Shared with arrays", "WGBS-only")
# Keep the memory footprint at chromosome level, and export aggregated
# 0.02-width distribution bins rather than tens of millions of CpG rows.
intersection_chr <- vector("list", 22L)
bin_chr <- vector("list", 22L * length(group_names))
summary_chr <- vector("list", 22L)
ib <- 0L

count_bins <- function(v) {
    if (anyNA(v) || any(!is.finite(v)) || any(v < 0 | v > 1))
        stop("Invalid mean-beta vector")
    idx <- findInterval(v, beta_bin_edges, all.inside = TRUE)
    ans <- tabulate(idx, nbins = length(beta_bin_edges) - 1L)
    if (sum(ans) != length(v)) stop("CpG beta bin total mismatch")
    as.numeric(ans)
}

for (ci in 1:22) {
    chrom <- chromosomes[ci]
    site <- load_site(ci)
    ix <- which(site$is_final)
    cache <- find_mean_cache(ci)
    if (!file.exists(cache)) stop("Missing mean-beta cache: ", cache,
                                  ". Run 'prepare' before 'tables'.")
    x <- readRDS(cache)
    if (!identical(x$pos, site$pos[ix]) ||
        !identical(as.integer(x$n_obs), as.integer(site$n_obs[ix]))) {
        stop("Mean-beta cache does not match site_statistics site stats: ", chrom)
    }
    pos <- x$pos
    obs <- x$n_obs
    mb <- x$mean_beta
    if (length(mb) != length(pos) || anyNA(mb) ||
        any(!is.finite(mb)) || any(mb < 0 | mb > 1)) {
        stop("Invalid cached mean-beta values for ", chrom)
    }
    if (anyNA(pos) || anyDuplicated(pos)) stop("Invalid final CpG positions: ", chrom)
    chip450 <- array_chr[["450K"]][[chrom]]
    chipv2 <- array_chr[["EPIC v2"]][[chrom]]
    in450 <- pos %in% chip450
    inv2 <- pos %in% chipv2
    shared <- in450 | inv2
    only <- !shared

    # seven mutually exclusive intersection counts.
    chip_union <- unique(c(chip450, chipv2))
    array_not_wgbs <- chip_union[!(chip_union %in% pos)]
    out450 <- array_not_wgbs %in% chip450
    outv2 <- array_not_wgbs %in% chipv2
    ac <- c(sum(only), sum(out450 & !outv2), sum(!out450 & outv2),
            sum(in450 & !inv2), sum(!in450 & inv2),
            sum(out450 & outv2), sum(in450 & inv2))
    intersection_chr[[ci]] <- data.frame(Chromosome = chrom, Region = intersection_names,
                                 CpG_Count = as.numeric(ac), stringsAsFactors = FALSE)

    # Compare both distributions using common 0.02 beta bins.
    groups <- list(
                   "Shared with arrays" = shared,
                   "WGBS-only" = only)
    for (nm in group_names) {
        flag <- groups[[nm]]
        v <- mb[flag]
        ib <- ib + 1L
        bin_chr[[ib]] <- data.frame(Chromosome = chrom, Group = nm,
                                    Bin_Index = seq_len(length(beta_bin_edges) - 1L),
                                    CpG_Count = count_bins(v), stringsAsFactors = FALSE)
    }

    summary_chr[[ci]] <- data.frame(
        Chromosome = chrom,
        Final_WGBS_CpGs = length(pos),
        Array_Shared_CpGs = sum(shared),
        WGBS_Only_CpGs = sum(only),
        stringsAsFactors = FALSE
    )
    cat("[", chrom, "] WGBS=", length(pos),
        "; shared=", sum(shared), "; WGBS-only=", sum(only),
        "\n", sep = "")
    rm(site, x, ix, pos, obs, mb, chip450, chipv2, in450, inv2, shared, only,
       chip_union, array_not_wgbs, out450, outv2, ac, groups)
    invisible(gc())
}

chr_summary <- do.call(rbind, summary_chr)
if (sum(chr_summary$Final_WGBS_CpGs) != expected_final) {
    stop("Final WGBS CpG count differs from expected: ", sum(chr_summary$Final_WGBS_CpGs))
}
if (any(chr_summary$Final_WGBS_CpGs != chr_summary$Array_Shared_CpGs + chr_summary$WGBS_Only_CpGs)) {
    stop("Shared + WGBS-only does not reconstruct all WGBS per chromosome")
}

# overlap table and reconciliation against independent array manifests.
overlap_chr <- do.call(rbind, intersection_chr)
overlap <- aggregate(CpG_Count ~ Region, data = overlap_chr, FUN = sum)
overlap <- overlap[match(intersection_names, overlap$Region), , drop = FALSE]
acount <- setNames(overlap$CpG_Count, overlap$Region)
wgbs_count <- sum(acount[c("WGBS only", "WGBS & 450K only",
                         "WGBS & EPIC v2 only", "All three")])
chip450_count <- sum(acount[c("450K only", "WGBS & 450K only",
                            "450K & EPIC v2 only", "All three")])
chipv2_count <- sum(acount[c("EPIC v2 only", "WGBS & EPIC v2 only",
                           "450K & EPIC v2 only", "All three")])
if (wgbs_count != expected_final || chip450_count != nrow(arrays[["450K"]]) ||
    chipv2_count != nrow(arrays[["EPIC v2"]])) {
    stop("Three-set overlap count validation failed")
}
overlap$Pct_of_union <- 100 * overlap$CpG_Count / sum(overlap$CpG_Count)
overlap_sets <- data.frame(Set = c("WGBS", "450K", "EPIC v2", "Two-array union"),
                     CpG_Count = c(wgbs_count, chip450_count, chipv2_count,
                                   nrow(arrays[["2-array union"]])),
                     stringsAsFactors = FALSE)

# per-bin percentage is normalised within each group.
beta_distribution_chr <- do.call(rbind, bin_chr)
beta_distribution <- aggregate(CpG_Count ~ Group + Bin_Index, data = beta_distribution_chr, FUN = sum)
beta_distribution_group_counts <- aggregate(CpG_Count ~ Group, data = beta_distribution, FUN = sum)
beta_distribution_group_counts <- beta_distribution_group_counts[match(group_names, beta_distribution_group_counts$Group), ]
stopifnot(identical(as.character(beta_distribution_group_counts$Group), group_names))
stopifnot(sum(beta_distribution_group_counts$CpG_Count) == expected_final,
          beta_distribution_group_counts$CpG_Count[1] == sum(chr_summary$Array_Shared_CpGs),
          beta_distribution_group_counts$CpG_Count[2] == sum(chr_summary$WGBS_Only_CpGs))
beta_distribution$Total_Group_CpGs <- beta_distribution_group_counts$CpG_Count[match(beta_distribution$Group, beta_distribution_group_counts$Group)]
beta_distribution$Pct_of_Group <- 100 * beta_distribution$CpG_Count / beta_distribution$Total_Group_CpGs
beta_distribution$Beta_Bin_Start <- (beta_distribution$Bin_Index - 1L) * beta_bin_width
beta_distribution$Beta_Bin_End <- pmin(1, beta_distribution$Bin_Index * beta_bin_width)
beta_distribution$Mean_Beta_Bin_Mid <- (beta_distribution$Beta_Bin_Start + beta_distribution$Beta_Bin_End) / 2
beta_distribution$Group <- factor(beta_distribution$Group, levels = group_names)
beta_distribution <- beta_distribution[order(beta_distribution$Group, beta_distribution$Bin_Index), , drop = FALSE]

# Guard original outputs: new directory for this revision; no overwrites.
if (dir.exists(table_dir)) {
    stop("Output directory already exists: ", table_dir,
         ". Preserve existing files and choose a fresh output directory to rerun.")
}
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
save_tsv(overlap, file.path(table_dir, "three_way_overlap.tsv"))
save_tsv(overlap_sets, file.path(table_dir, "set_sizes.tsv"))
save_tsv(beta_distribution, file.path(table_dir, "mean_beta_distribution.tsv"))
