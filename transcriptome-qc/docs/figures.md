# Figure methods and interpretation

## Figure 5 · Whole-blood RNA-seq

Use the intersection of eligible IDs, complete paired FastQC reports, count columns and expression columns. Duplicate reports are accepted only when the source filename and parsed content agree. Missing provider or demographic annotations do not redefine this intersection. Report the valid count per metric separately.

| Panel | Quantity | Calculation |
| --- | --- | --- |
| a | Sequencing yield | Provider-reported Gb per sample. The study plot displays up to 50 Gb. Summary statistics use all finite values. |
| b | Base quality | Plot the FastQC mean Phred score at each bin midpoint, separately for R1 and R2. Show individual traces, median and interquartile range. |
| c | Q30 bases | Sort the provider's per-sample percentages in ascending order. |
| d | Mapping ratio | Plot the provider's mapping percentages. |
| e | Detected genes | Count rows with at least three reads in each column of the full count matrix. Rank independently of c. |
| f | Expression PCA | Use all rows of the supplied log2FPKM matrix. Center genes without scaling. Display the same PC1 and PC2 by sex, age group and library construction batch. |

The study's per-sample detection count uses 58,395 rows. The supplied expression matrix for PCA has 23,906 rows. The upstream prevalence criterion in the manuscript is at least three reads in at least 15% of samples. It is not reapplied during plotting. Age groups start at 30, 40, 50, 60 and 70 years. The library construction field is distinct from an independently recorded sequencing run.

## Figure 6 · Plasma exRNA-seq

Use each participant's highest numbered available processing batch. Do not fill its missing measurements from other batches. Select raw R1 independently among eligible participants. Prefer the highest numeric R prefix before the first hyphen. Skip ambiguous ties across distinct filenames. For duplicate reports of one filename, prefer ZIP and then the newest copy. The audit records how often R1 totals differ from the selected processing input. This workflow describes QC distributions and does not apply subsequent expression analysis cutoffs to the plotted libraries.

| Panel | Quantity | Calculation |
| --- | --- | --- |
| a | Read yield | Raw input reads and the row sum of the filtered length table, in millions. |
| b | Raw R1 quality | Restrict FastQC bins to the first 30 bp, then plot their visible midpoints. Show sample traces, median and interquartile range. |
| c | Read length | Divide each length count by that sample's total over all lengths. Display from the first positive length to 100 nt without renormalizing. |
| d | Mapping rate | 100 × genome / reads_used_for_alignment. |
| e | miRNA yield | Sum the miRNA biotype counts per sample and divide by one million. A missing class in an observed profile counts as zero. An absent profile remains missing. |
| f | Biotype composition | Divide each biotype count by the sample's sum over all classified biotypes. Sort by decreasing miRNA fraction and group less abundant classes as Other. |

Two summary tables retain the denominator explicitly. The plotted 100% stacks correspond to `percent_classified.tsv`. The separate `percent_genome_mapped.tsv` divides by the genome-mapped read total. These percentages are not interchangeable. Both summarize per-sample fractions using the median and quartiles.

Each run produces aggregate TSV tables and figures. Individual curves and points can still represent individual participants. Review permissions before sharing any results generated with study data.
