# Figure 4 · Whole-genome bisulfite sequencing

Run the following commands from the repository root. The first generates aggregate examples, with 23 paired-end QC records and 24 methylation samples. The second uses study tables and a separately supplied paired-end table.

```sh
Rscript --vanilla run.R --example --figure 4 --out results/wgbs
bash wgbs/plotting/run.sh /private/tables /private/figure4 /private/WGBS_QC_sample_metrics.tsv
```

For the shared R launcher put the paired-end file in the root of the `wgbs/` input folder alongside the following subdirectories. [The example generator](../examples/wgbs.R) gives the exact columns and category order.

| Panels | Path | Tables |
| --- | --- | --- |
| a,b | input root | WGBS_QC_sample_metrics.tsv with sampleID, yield_Gb, R1_Q30_pct and R2_Q30_pct |
| c–f | 02_quality_control | CpG_coverage_by_sample.tsv, postQC_completeness_by_sample.tsv, postQC_site_missingness.tsv, SD_histogram_bins.tsv, SD_tiers.tsv |
| g | 03_annotation | functional_coverage.tsv |
| h,i | 04_array_comparison | three_way_overlap.tsv, set_sizes.tsv, mean_beta_distribution.tsv |

Study mode checks 1,007 paired-end records and 1,008 methylation samples. Both modes check denominators, overlap identities, histogram binning and normalized percentages. The example keeps study-scale site totals as aggregate counts. It does not simulate millions of genomic rows. Figure 4h is a schematic with fixed circle geometry. The plotting wrapper accepts `WGBS_FONT_DIR` on fontconfig systems. Set `WGBS_FULL_EXPORT=1` for additional panel PDFs and a large TIFF.

The ten real methylation summaries are unavailable for independent verification. The example generates all ten files locally. It groups sites by the number of missing observations among 24 synthetic samples. A single missing observation represents 4.17%, so the interval above zero through 1% is empty. The example checks the total number of missing observations across samples and sites, the strict below-10% retention rule and both annotation partitions. Enhancers can overlap those partitions. See [validation scope](../VALIDATION.md).

## Rebuild the paired-end input for panels a and b

[paired_qc.R](paired_qc.R) reads a curated tab-separated manifest with sampleID, file (absolute path to an fqStat report) and source_name (original FASTQ basename ending in _1 or _2, optionally with R before the digit, followed by .fq or .fastq and optional .gz). If a status field is supplied, only valid_unique records enter the analysis. Exclude incomplete folders, resolve duplicate reports and check participant eligibility before use. Each run needs one report per end with matching read counts. The script validates per-position base and quality counts, sums runs within each read end, and derives Q30 percentages from the summed counts. Yield is the sum of bases from both ends divided by one billion.

```sh
Rscript --vanilla wgbs/paired_qc.R /private/manifest.tsv /private/WGBS_QC_sample_metrics.tsv
```

## Optional analysis

```sh
bash wgbs/analysis/run_analysis.sh /private/wgbs_inputs /private/new_wgbs_analysis
```

This workflow needs the original object structures and chromosome order. Supply per-sample RData files under `raw_data/`, autosomal beta matrices under `postqc_preimputation/` and annotations under `annotations/`. The latter include gencode.v50.annotation.gtf.gz, GRCh38-cCREs.ELS.bed, cpgIslandExt.txt.gz and the array coordinates in arrays/450K.hg38.tsv and arrays/EPICv2.hg38.tsv. The alternative array export uses hg19ToHg38.over.chain and the annotation packages listed in [export_array_hg38.R](analysis/04_array_comparison/export_array_hg38.R).

The analysis uses Bash, awk, gzip, R, data.table, GenomicRanges and IRanges. Array export also uses minfi, rtracklayer and S4Vectors. The output tables directory supplies the ten methylation tables. Paired-end raw-read QC is supplied separately. Keep all intermediate files private.

