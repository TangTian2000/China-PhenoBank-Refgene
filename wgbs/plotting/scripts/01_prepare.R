#!/usr/bin/env Rscript
# Prepare the manuscript data from the ten QC and methylation summary tables.
args <- commandArgs(TRUE)
if (!length(args) %in% 2:3) stop("Usage: Rscript 01_prepare.R TABLES PREPARED [PAIRED_QC_TSV]")
root <- normalizePath(args[1], mustWork = TRUE)
outdir <- args[2]
dir.create(file.path(outdir, "source_data"), showWarnings = FALSE, recursive = TRUE)
COL <- c(blue = "#4DADC0", teal = "#52A88C", ochre = "#D4A738",
         coral = "#DF806E", mauve = "#B19EC7", gray = "#000000", ink = "#000000")
TIERS <- c("<0.02", "0.02\u2013<0.05", "0.05\u2013<0.10", "\u22650.10")
# Select one layout for the complete input set. Do not mix runs.
legacy <- !dir.exists(file.path(root, "02_quality_control")) && dir.exists(file.path(root, "Figure1"))
read_tsv <- function(relative, archived) {
  if (legacy) relative <- archived
  p <- file.path(root, relative)
  if (!file.exists(p)) stop("Missing source table: ", p)
  read.delim(p, check.names = FALSE, stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM")
}
write_tsv <- function(x, filename) {
  write.table(x, file.path(outdir, "source_data", filename), sep = "\t",
              quote = FALSE, row.names = FALSE, na = "NA", fileEncoding = "UTF-8")
}
valid_numeric <- function(x, label, lower = 0, upper = Inf) {
  if (!is.numeric(x) || any(!is.finite(x)) || any(x < lower | x > upper)) stop("Invalid ", label)
}
# Mapping and guards: each panel uses the same statistic as its source figure.
# Paired-end QC is supplied as a finished table.
qc_file <- if (length(args) == 3) args[3] else file.path(root, "WGBS_QC_sample_metrics.tsv")
if (length(args) == 2 && !file.exists(qc_file)) {
  # Also accept the original study directory layout.
  qc_file <- Sys.glob(file.path(root, "*", "QC_figures", "WGBS_QC_sample_metrics.tsv"))
  if (length(qc_file) != 1L) stop("Place WGBS_QC_sample_metrics.tsv in the input root")
}
qc <- read.delim(qc_file, fileEncoding = "UTF-8-BOM", colClasses = c(sampleID = "character"))
A <- qc[, c("sampleID", "yield_Gb")]
B <- rbind(data.frame(sampleID = qc$sampleID, Read = "R1", Q30_pct = qc$R1_Q30_pct),
           data.frame(sampleID = qc$sampleID, Read = "R2", Q30_pct = qc$R2_Q30_pct))
B$Read <- factor(B$Read, levels = c("R1", "R2"))
C <- read_tsv("02_quality_control/CpG_coverage_by_sample.tsv", "Figure1/Figure1_A_CpG_coverage_by_sample_replot.tsv")
C$Depth_Threshold <- factor(C$Depth_Threshold,
                            levels = c(">=1x", ">=5x", ">=10x", ">=20x", ">=30x"),
                            labels = c("\u22651\u00d7", "\u22655\u00d7", "\u226510\u00d7", "\u226520\u00d7", "\u226530\u00d7"))
D <- read_tsv("02_quality_control/postQC_completeness_by_sample.tsv", "Figure1/Figure1_C_postQC_completeness_by_sample_replot.tsv")
E <- read_tsv("02_quality_control/postQC_site_missingness.tsv", "Figure1/Figure1_D_postQC_site_missingness_replot.tsv")
E$Group <- factor(E$Missingness_Group,
                  levels = c("0%", "(0,1%]", "(1,5%]", "(5,10%]", "(10,25%]", ">25%"),
                  labels = c("0", "0\u20131", "1\u20135", "5\u201310", "10\u201325", ">25"))
F <- read_tsv("02_quality_control/SD_histogram_bins.tsv", "Figure2/Figure2_B_SD_histogram_bins.tsv")
F$Tier <- factor(cut(F$SD_Midpoint, breaks = c(0, .02, .05, .10, Inf),
                    right = FALSE, labels = TIERS), levels = TIERS)
Fpie <- read_tsv("02_quality_control/SD_tiers.tsv", "Figure2/Figure2_D_SD_tier_pie_data.tsv")
Fpie$Tier <- factor(TIERS, levels = TIERS)
G <- read_tsv("03_annotation/functional_coverage.tsv", "Figure2/Figure2_C_functional_coverage.tsv")
region_levels <- c("Promoter", "Gene body", "Intergenic", "Enhancer", "CpG island", "Shore", "Shelf", "Open sea")
if (!setequal(G$Region, region_levels)) stop("Unexpected functional annotation groups")
G <- G[match(region_levels, G$Region), ]
G$Region <- factor(G$Region, levels = rev(region_levels))
G$Annotation <- factor(G$Annotation, levels = c("Gene annotation", "Regulatory element", "CpG context"))
G$Colour <- c(rep(COL["blue"], 3), COL["ochre"], rep(COL["mauve"], 4))
H <- read_tsv("04_array_comparison/three_way_overlap.tsv", "Figure3/plots_and_tables/Figure3_A_three_way_overlap.tsv")
Hsets <- read_tsv("04_array_comparison/set_sizes.tsv", "Figure3/plots_and_tables/Figure3_A_set_sizes.tsv")
I <- read_tsv("04_array_comparison/mean_beta_distribution.tsv", "Figure3/plots_and_tables/Figure3_B_mean_beta_distribution.tsv")
I <- I[I$Group %in% c("Shared with arrays", "WGBS-only"), ]
I$Group <- factor(I$Group, levels = c("Shared with arrays", "WGBS-only"))

# Check the underlying numerators and denominators before dropping identifiers.
agree <- function(x, y) {
  stopifnot(length(x) == length(y), all(is.finite(x)), all(abs(x - y) < 1e-8))
}
if (all(c("R1_bases", "R2_bases", "R1_q30_bases", "R2_q30_bases") %in% names(qc))) {
  agree(A$yield_Gb, (qc$R1_bases + qc$R2_bases) / 1e9)
  agree(B$Q30_pct, 100 * c(qc$R1_q30_bases / qc$R1_bases, qc$R2_q30_bases / qc$R2_bases))
}
stopifnot(!anyDuplicated(A$sampleID), !anyDuplicated(D$Sample_ID),
          !anyNA(C$Depth_Threshold), all(table(C$Sample_ID, C$Depth_Threshold) == 1),
          setequal(C$Sample_ID, D$Sample_ID), all(D$Total_QC_CpGs == 18006145),
          all(D$Valid_CpGs + D$Missing_CpGs == D$Total_QC_CpGs),
          sum(E$CpG_Count) == 18006145, identical(as.integer(E$Group), 1:6),
          nrow(G) == 8, !anyNA(G$Annotation))
agree(D$Completeness_Pct, 100 * D$Valid_CpGs / D$Total_QC_CpGs)
agree(E$Percentage, 100 * E$CpG_Count / sum(E$CpG_Count))
agree(F$SD_Midpoint, seq(.0025, .7175, .005))
agree(F$Percentage, 100 * F$CpG_Count / sum(F$CpG_Count))
agree(Fpie$SD_Min_Inclusive, c(0, .02, .05, .1))
agree(Fpie$Proportion_Pct, 100 * Fpie$CpG_Count / sum(Fpie$CpG_Count))
stopifnot(identical(H$Region, c("WGBS only", "450K only", "EPIC v2 only",
          "WGBS & 450K only", "WGBS & EPIC v2 only", "450K & EPIC v2 only", "All three")),
          identical(Hsets$Set, c("WGBS", "450K", "EPIC v2", "Two-array union")))
n <- H$CpG_Count
agree(Hsets$CpG_Count, c(sum(n[c(1,4,5,7)]), sum(n[c(2,4,6,7)]),
                         sum(n[c(3,5,6,7)]), sum(n[-1])))
agree(Hsets$CpG_Count[1], sum(F$CpG_Count))
# Both supported sample counts make an exact 10% missing rate impossible.
# Thus the first four e bins must contain the sites used in f through i.
if (nrow(D) %% 10L != 0L) agree(sum(E$CpG_Count[1:4]), sum(F$CpG_Count))
for (indices in list(1:3,5:8)) {
  agree(sum(G$Final_CpGs[indices]), sum(F$CpG_Count))
  agree(sum(G$Reference_CpGs[indices]), 27852739)
}
agree(I$Mean_Beta_Bin_Mid, rep(seq(.01, .99, .02), 2))
agree(I$Total_Group_CpGs, rep(c(sum(n[c(4,5,7)]), n[1]), each = 50))
agree(I$Pct_of_Group, 100 * I$CpG_Count / I$Total_Group_CpGs)
stopifnot(all(table(I$Group) == 50))
A$sampleID <- B$sampleID <- C$Sample_ID <- D$Sample_ID <- NULL
valid_numeric(A$yield_Gb, "raw yield")
valid_numeric(B$Q30_pct, "Q30", upper = 100)
valid_numeric(C$Coverage_Pct, "coverage", upper = 100)
valid_numeric(D$Completeness_Pct, "completeness", upper = 100)
valid_numeric(E$Percentage, "site missingness", upper = 100)
valid_numeric(F$Percentage, "SD histogram", upper = 100)
valid_numeric(Fpie$Proportion_Pct, "SD tier composition", upper = 100)
valid_numeric(G$Reference_Coverage_Pct, "functional retention", upper = 100)
valid_numeric(I$Pct_of_Group, "mean-beta histogram", upper = 100)
demo <- Sys.getenv("CPB_EXAMPLE") == "1"
expected <- if (demo) 24L else 1008L
stopifnot(nrow(A) == expected - 1L, nrow(B) == 2L * (expected - 1L),
          nrow(C) == 5L * expected, nrow(D) == expected,
          sum(F$CpG_Count) == 15502416, sum(Fpie$CpG_Count) == sum(F$CpG_Count),
          abs(sum(Fpie$Proportion_Pct) - 100) < 1e-8,
          all(abs(G$Reference_Coverage_Pct - 100 * G$Final_CpGs / G$Reference_CpGs) < 1e-8))
# The original hist() bins and exact site-level cut() tiers differ by one
# boundary observation at SD=0.05. Preserve both published source tables;
# do not infer exact tiers by summing rounded histogram bins.
tier_audit <- data.frame(Tier = TIERS,
                          Histogram_Bin_Count = vapply(TIERS, function(t) sum(F$CpG_Count[F$Tier == t]), numeric(1)),
                          Exact_Site_Tier_Count = Fpie$CpG_Count)
tier_audit$Difference <- tier_audit$Histogram_Bin_Count - tier_audit$Exact_Site_Tier_Count
stopifnot(all(abs(tier_audit$Difference) <= 1))
write_tsv(tier_audit, "f_histogram_vs_exact_tiers_audit.tsv")
for (group in levels(I$Group)) stopifnot(abs(sum(I$Pct_of_Group[I$Group == group]) - 100) < 1e-8)
tables <- list(A=A, B=B, C=C, D=D, E=E, F=F, Fpie=Fpie, G=G, H=H, Hsets=Hsets, I=I)
for (nm in names(tables)) {
  write_tsv(tables[[nm]], paste0(tolower(nm), "_plot_data.tsv"))
}
saveRDS(tables, file.path(outdir, "plot_data.rds"))
message("Prepared 11 tables in ", outdir)
