# Input formats

Use the following layout under the directory supplied to `--input`. For a single figure, only the corresponding inputs and eligibility column are needed. The example generator creates working copies of all these formats.

```text
samples.tsv
metadata.tsv
provider.tsv
count.rds
log2fpkm.rds
whole_blood/
plasma/
exceRpt/
  batch1/
    exceRpt_readMappingSummary.txt
    exceRpt_ReadLengths.txt
    exceRpt_biotypeCounts.txt
  batch2/ ... batch7/
```

## Participant keys and reports

Use unique character identifiers. Preserve leading zeros. Harmonize source identifiers privately before running the code. Supply UTF-8 tab-delimited text with a header and no quoting.

- `samples.tsv` has one row per participant. Use `sampleID`, `whole_blood` and `plasma`. A value of YES marks eligibility for that assay.
- Place whole-blood paired reports under `whole_blood/` and plasma raw R1 reports under `plasma/`. Nested folders are supported. The parser reads `*_fastqc.zip` or extracted `fastqc_data.txt`. A ZIP must contain one such member. No FASTQ files are needed.
- The FastQC Filename field identifies sample and read end. Use distinct R1 and R2 tokens, for example `R12-SYN0001_R1.fastq.gz`. The default sample match is eight digits, V and three digits, or SYN and four digits. Use `--id-pattern` to specify an alternative regular expression for FastQC. For other identifier formats, use exact uppercase keys in all exceRpt tables. Avoid including additional participant IDs in directory names.
- FastQC must include Basic Statistics (Filename and Total Sequences) and Per base sequence quality (Base and Mean). Whole blood also uses %GC and Sequence Length Distribution to check completeness. Study reports used FastQC 0.13.0. The synthetic fixtures include only fields needed here.

## Figure 5

- `count.rds` is an unfiltered gene-by-sample numeric matrix or data frame of non-negative integer counts. `log2fpkm.rds` contains the supplied filtered log2FPKM values. The matrices may have different genes and sample sets. Both need unique participant IDs as column names, with gene labels in row names if available.
- `metadata.tsv` contains `sampleID`, `sex` (Female, Male, F or M) and numeric `age` in years. Missing annotations are retained and labeled Missing.
- `provider.tsv` contains `sampleID`, `yield_Gb`, `total_reads_M`, `Q30_pct`, `GC_pct`, `mapping_pct` and `library_construction`. Percentages are in the range 0 to 100. Only yield, Q30, mapping and library batch are plotted. If the TSV is absent, `provider.xlsx` is read from sheet 1 using the original labels in `wb_provider()`. The original workbook's spelling of the total reads field is preserved there.

## Figure 6

Use seven numbered directories with the three tab-delimited files shown above. The first column of each table contains the row identifiers.

| File | Rows | Other columns |
| --- | --- | --- |
| exceRpt_readMappingSummary.txt | Samples | input, genome, reads_used_for_alignment and optional rRNA and UniVec_contaminants |
| exceRpt_ReadLengths.txt | Samples | Counts under numeric read lengths in nt |
| exceRpt_biotypeCounts.txt | Biotypes | One count column per sample. Fractional assignments are retained |

The original miRNA feature count file was used in an earlier analysis. Panel 6e uses the miRNA row of the biotype count matrix. The seven batches were checked for entries found only in the earlier feature tables before reducing the input set.
