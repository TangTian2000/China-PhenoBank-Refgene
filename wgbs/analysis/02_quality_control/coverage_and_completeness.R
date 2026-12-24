#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Supply the analysis output directory")
base <- normalizePath(args[1], mustWork = TRUE)
suppressPackageStartupMessages(library(data.table))
root <- base
outdir <- file.path(base, "tables", "02_quality_control")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

f_qc <- file.path(root, "QC_results", "WGBS_QC_summary.tsv")
f_sample <- file.path(root, "QC_results", "02_quality_control", "PostQC_sample_summary.tsv")
f_site <- file.path(root, "QC_results", "02_quality_control", "PostQC_site_missingness_bins.tsv")
for (f in c(f_qc, f_sample, f_site)) {
  if (!file.exists(f)) stop("Input file does not exist: ", f)
}

qc <- fread(f_qc, colClasses=c(Sample_ID="character"))
sample <- fread(f_sample, colClasses=c(Sample_ID="character"))
site <- fread(f_site)

need_cols <- function(dt, wanted, file_label) {
  miss <- setdiff(wanted, names(dt))
  if (length(miss)) stop("Missing columns in ", file_label, ": ", paste(miss, collapse = ", "))
}

coverage_cols <- c("Pct_ge_1x", "Pct_ge_5x", "Pct_ge_10x", "Pct_ge_20x", "Pct_ge_30x")
need_cols(qc, c("Sample_ID", coverage_cols), basename(f_qc))
need_cols(sample, c("Sample_ID", "Total_QC_CpGs", "Valid_CpGs", "Missing_CpGs", "Completeness_Pct"), basename(f_sample))
need_cols(site, c("Missingness_Group", "CpG_Count", "Percentage"), basename(f_site))

if (anyDuplicated(qc$Sample_ID) || anyDuplicated(sample$Sample_ID)) stop("Duplicate Sample_ID in a sample-level summary")
if (!setequal(qc$Sample_ID, sample$Sample_ID)) stop("Sample IDs differ between raw-QC and post-QC tables")
if (nrow(qc) != 1008L) warning("Expected 1,008 samples but found ", nrow(qc))

# WGBS_batch_QC.R and postQC_summary.R already emit percentages.
stopifnot(all(qc$Status == "OK"))
for (k in c(1,5,10,20,30)) {
  observed <- qc[[paste0("Pct_ge_", k, "x")]]
  count <- qc[[paste0("CpGs_ge_", k, "x")]]
  stopifnot(length(count) == nrow(qc), all(observed == round(count / qc$Total_CpGs * 100, 4)))
}
# ---------- Coverage and completeness ----------
# 1,008 samples x 5 read-depth thresholds; reference CpGs before cohort filtering.
coverage <- melt(qc[, c("Sample_ID", coverage_cols), with = FALSE],
          id.vars = "Sample_ID", measure.vars = coverage_cols,
          variable.name = "Depth_Code", value.name = "Coverage_Pct")
depth_labels <- c(">=1x", ">=5x", ">=10x", ">=20x", ">=30x")
coverage[, Depth_Threshold := factor(Depth_Code, levels = coverage_cols, labels = depth_labels)]
setcolorder(coverage, c("Sample_ID", "Depth_Threshold", "Coverage_Pct", "Depth_Code"))

# post-QC, pre-imputation sample completeness; denominator is QC-retained CpGs.
completeness <- sample[, .(Sample_ID, Total_QC_CpGs, Valid_CpGs, Missing_CpGs, Completeness_Pct)]

# site missingness categories; original counts and computed percentages.
site_groups <- c("0%", "(0,1%]", "(1,5%]", "(5,10%]", "(10,25%]", ">25%")
site[, Missingness_Group := trimws(as.character(Missingness_Group))]
unknown_groups <- setdiff(unique(site$Missingness_Group), site_groups)
if (length(unknown_groups)) stop("Unrecognized missingness groups: ", paste(unknown_groups, collapse=", "))
missingness <- site[, .(CpG_Count = sum(as.numeric(CpG_Count), na.rm=TRUE)), by=Missingness_Group]
missingness <- merge(data.table(Missingness_Group=site_groups), missingness, by="Missingness_Group", all.x=TRUE, sort=FALSE)
missingness[is.na(CpG_Count), CpG_Count := 0]
missingness[, Percentage := 100 * CpG_Count / sum(CpG_Count)]
missingness[, Missingness_Group := factor(Missingness_Group, levels=site_groups)]
setorder(missingness, Missingness_Group)

# Validation: sample and site summaries use the same 18,006,145 post-QC CpG denominator.
qc_site_n <- unique(completeness$Total_QC_CpGs)
if (length(qc_site_n) != 1L) warning("Total_QC_CpGs is inconsistent across samples")
if (length(qc_site_n) == 1L && sum(missingness$CpG_Count) != qc_site_n) {
  warning("Site counts (", sum(missingness$CpG_Count), ") differ from sample completeness denominator (", qc_site_n, ")")
}

# Export sample and site statistics.
fwrite(coverage, file.path(outdir, "CpG_coverage_by_sample.tsv"), sep="\t")
fwrite(completeness, file.path(outdir, "postQC_completeness_by_sample.tsv"), sep="\t")
fwrite(missingness, file.path(outdir, "postQC_site_missingness.tsv"), sep="\t")
