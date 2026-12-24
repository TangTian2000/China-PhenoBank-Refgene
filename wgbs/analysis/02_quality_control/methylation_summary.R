#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Supply the analysis output directory")
base_dir <- normalizePath(args[1], mustWork = TRUE)
out_dir <- file.path(
    base_dir, "QC_results", "site_statistics"
)

site_dir <- file.path(
    out_dir, "site_stats"
)

expected_postqc <- 18006145L
expected_final <- 15502416L
f_sd_hist <- file.path(out_dir, "CpG_SD_distribution.tsv")
f_site <- file.path(site_dir, sprintf("chr%02d_sites.rds", 1:22))
new_dir <- file.path(base_dir, "tables", "02_quality_control")
save_summary_tsv <- function(x, name) {
    write.table(x, file=file.path(new_dir, name), sep="\t",
                row.names=FALSE, col.names=TRUE, quote=FALSE, na="NA")
}

# --------------------------------------------------------
# SD histogram: reuse the ORIGINAL stats output (exact counts)
# --------------------------------------------------------
sd_bins_input <- read.delim(f_sd_hist, check.names=FALSE)
sd_fields <- c("SD_Midpoint", "CpG_Count", "Percentage")
if (!all(sd_fields %in% names(sd_bins_input))) {
    stop("SD histogram lacks fields: ", paste(setdiff(sd_fields,names(sd_bins_input)),collapse=", "))
}
if (any(!is.finite(sd_bins_input$SD_Midpoint)) ||
    any(!is.finite(sd_bins_input$CpG_Count)) ||
    any(sd_bins_input$CpG_Count < 0)) stop("Invalid SD histogram values")
sd_bins <- sd_bins_input[order(sd_bins_input$SD_Midpoint), sd_fields, drop=FALSE]
sd_bins$Percentage <- 100 * sd_bins$CpG_Count / sum(sd_bins$CpG_Count)
# Original histogram bin width = 0.005 (from sd_breaks).
sd_bins$SD_Bin_Start <- sd_bins$SD_Midpoint - 0.0025
sd_bins$SD_Bin_End <- sd_bins$SD_Midpoint + 0.0025

# --------------------------------------------------------
# Exact SD tiers from individual sites
#    For accuracy use individual observed beta SD, NOT histogram midpoints.
#    Bands are descriptive, not validated biological thresholds.
# --------------------------------------------------------
tier_labels <- c("Low (<0.02)", "Moderate (0.02–<0.05)",
                 "High (0.05–<0.10)", "Very high (>=0.10)")
tier_min <- c(0, 0.02, 0.05, 0.10)
tier_max <- c(0.02, 0.05, 0.10, Inf)
tier_breaks <- c(-Inf, 0.02, 0.05, 0.10, Inf)
tier_counts <- integer(4)
audit_rows <- vector("list", 22)

for (chr in 1:22) {
    x <- readRDS(f_site[chr])
    if (!is.list(x) || !all(c("sd", "is_final", "pos") %in% names(x)) ||
        length(x$sd) != length(x$is_final) ||
        length(x$pos) != length(x$is_final)) {
        stop("Unexpected site_stats structure: ", f_site[chr])
    }
    flag <- as.logical(x$is_final)
    if (anyNA(flag)) stop("NA in is_final: ", f_site[chr])
    val <- x$sd[flag]
    n_invalid <- sum(!is.finite(val))
    val <- val[is.finite(val)]
    if (any(val < 0 | val > 1)) stop("Invalid SD range in ", f_site[chr])
    labels_idx <- cut(val, breaks=tier_breaks, labels=FALSE, right=FALSE)
    tier_counts <- tier_counts + tabulate(labels_idx, nbins=4)
    audit_rows[[chr]] <- data.frame(
        Chromosome=paste0("chr",chr),
        PostQC_CpGs=length(flag), Final_CpGs=sum(flag),
        Valid_SD_CpGs=length(val), Missing_SD_CpGs=n_invalid
    )
    rm(x, flag, val, labels_idx)
    invisible(gc(verbose=FALSE))
}
sd_tiers_audit <- do.call(rbind, audit_rows)
if (sum(sd_tiers_audit$PostQC_CpGs) != expected_postqc ||
    sum(sd_tiers_audit$Final_CpGs) != expected_final) {
    stop("Site counts do not match expected postQC/final counts: ",
         sum(sd_tiers_audit$PostQC_CpGs), "/", sum(sd_tiers_audit$Final_CpGs))
}
if (sum(tier_counts) != sum(sd_tiers_audit$Valid_SD_CpGs)) {
    stop("SD strata counts differ from valid SD count")
}
if (sum(sd_bins$CpG_Count) != sum(tier_counts)) {
    stop("SD histogram totals differ from site_stats; rerun site_statistics.R")
}
sd_tiers <- data.frame(
    SD_Group=tier_labels, SD_Min_Inclusive=tier_min,
    SD_Max_Exclusive=tier_max, CpG_Count=tier_counts,
    Proportion_Pct=100 * tier_counts / sum(tier_counts),
    stringsAsFactors=FALSE
)
sd_tiers$Cumulative_Pct <- cumsum(sd_tiers$Proportion_Pct)
sd_tiers$SD_Group <- factor(sd_tiers$SD_Group, levels=tier_labels)
dir.create(new_dir, recursive=TRUE, showWarnings=FALSE)
if (!dir.exists(new_dir)) stop("Cannot create output directory: ", new_dir)
save_summary_tsv(sd_bins, "SD_histogram_bins.tsv")
save_summary_tsv(sd_tiers, "SD_tiers.tsv")
