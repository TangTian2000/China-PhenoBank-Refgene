# Figure 3 and Supplementary Figure S1 · WGS

Run from the repository root. The launcher processes all five input tables. The standalone command supports subsets of the workflow.

```sh
Rscript --vanilla run.R --example --figure 3 --out results/wgs
Rscript --vanilla wgs/plot.R /private/tables /private/qc --qc-only
Rscript --vanilla wgs/plot.R /private/tables /private/annotation --annotations-only
```

## Sample QC

The QC branch retains the original six-panel calculations and assigns manuscript panel letters. Inputs are tab-separated with headers. All percentages use a 0–100 scale. The input metrics table defines the preselected cohort. The study workflow excluded one failed FastQC sample upstream. The script checks both read ends and the GC totals for each retained ID and writes QC_summary.tsv.

| File | Required fields and meaning |
| --- | --- |
| WGS_common_sample_metrics.tsv | One row per volunteerID with yield_Gb, chrA_COVERAGE, PERCENT_DUPLICATION, PCT_MAPPED and PCT_PROPERLY_PAIRED |
| plot_B_per_base_quality.tsv | volunteerID, read_end (R1 or R2), Base (FastQC bin), position (bin midpoint) and mean_phred |
| plot_C_sample_GC_distribution.tsv | volunteerID, GC and percent, with R1 and R2 read counts pooled per sample before normalization |

3a uses mean autosomal depth from the provider. 3b ranks the provider's alignment duplication rate. S1a reports yield, S1b shows per-position mean Phred scores, S1c shows GC profiles and S1d compares mapping with proper pairing. Heavy curves show medians across samples.

To rebuild the two curve tables, provide a reviewed TSV with columns `volunteerID`, `read_end` and `file` (one absolute FastQC ZIP path per end). Resolve duplicates and sample eligibility before preparing this manifest. The code reads only the quality and GC modules. Add the matching provider metrics table to the new output directory before plotting.

```sh
Rscript --vanilla wgs/fastqc_curves.R /private/fastqc_manifest.tsv /private/new_wgs_tables
```

## Variant summaries

The following interfaces reconstruct 3c–e from already grouped counts. See [the generator](../examples/wgs.R) for fixture construction. Only synthetic counts are distributed.

- **3c** reads `af_counts.tsv` with columns `bin`, `type` and `count`. Supply SNV and INDEL for each of AC1, AC2, other_low, middle and high. The [binning function](af_bins.R) accepts integer allele counts (AC), called allele totals (AN), type and optional multiplicity (count). The example uses the minor allele as the counted allele, assigns AC 1 and 2 first and then groups the remainder by AC/AN below 0.005, from 0.005 through 0.05 inclusive, and above 0.05. This is an explicit example convention. The study figure uses AF on the axis and MAF in the caption. Confirm the counted allele before applying the function to a new dataset.
- **3d,e** read `annotation_counts.tsv` with columns `group`, `category`, `maf_bin` and `count`. For both location and coding supply one count per category per bin, including zeroes. Table S2 defines low as MAF below 0.005, middle as 0.005 through 0.05 inclusive and high as above 0.05. Each ring uses its own group total. Include Unknown in coding to retain the full denominator. The coding ring merges insertion and deletion subtypes. The stacked bars retain detailed terms, omit Unknown and normalize within each category. Verify category names and coding totals before using the table for publication.

The plotting script exports the ten counts for 3c and a TSV with counts, denominators and percentages for each part of 3d and 3e. It checks the total number of variants across panels and the coding subtotal within each MAF bin. Use the label `Coding and splicing regions` for the parent category. The example also checks MAF totals across panels because the counted allele in that example is always the minor allele.

## Earlier analysis utilities

[prepare_variants.sh](prepare_variants.sh) transcribes the supplied command notes. It needs bcftools, PLINK, ANNOVAR, the matching hg38 reference and locally available databases. Supply the samples to exclude, including reference materials. The notes describe annotation of the original biallelic branch. The script keeps split multiallelic calls separate.

```sh
bash wgs/prepare_variants.sh cohort.vcf.gz exclusions.txt hg38.fa humandb /private/new_variants
```

The six [contributor utilities](annotation/) run separately. Use a fresh private working directory for each analysis. Input formatting and joins between PLINK and ANNOVAR products require independently prepared tables. These utilities do not produce the two plotting inputs automatically.

| Prefix | Inputs and output |
| --- | --- |
| 0 | Python script taking a merged TSV with CLNSIG and MAF, followed by an output TSV |
| 1 | Python script taking a merged TSV with MAF and dbNSFP prediction columns for SIFT, PolyPhen-2 and MutationTaster, followed by an output TSV |
| 2 | R script reading annovar_my_results.hg38_multianno.txt with rsid and refGene fields in columns 6 and 9, plus whitespace-delimited frequency.frq with rsid and maf. Writes location, function and unmatched-key tables. |
| 3, 4 | R scripts reading location.txt or coding.txt respectively, with tab-separated refGene fields in columns 6 and 9. Save separate donut plots. |
| 5 | R script reading frq_figure.txt with Type and AF. This historical four-bin chart differs from Figure 3c. |

Utility 2 expects standardized consequence names. Its handling of MAF exactly equal to 0.005 was aligned to Table S2 and the Python utilities. The historical function groups pool some indel terms required separately for 3e. These scripts use Python with pandas and NumPy or R with dplyr, tidyr, RColorBrewer, ggplot2 and scales.

