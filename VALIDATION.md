# Validation and scope

The example suite uses fixed seeds. It exercises data readers, summary calculations and plotting. It does not estimate scientific effects from the example values. Run `Rscript --vanilla tests/check_example.R OUTPUT_DIR` after a full example run and `bash tests/twins.sh` for the twin pairing logic.

## Tested plotting environment

R 4.6.1 on Windows with ggplot2 4.0.3, gtable 0.3.6, scales 1.4.0, readxl 1.5.0, ragg 1.5.2, systemfonts 1.3.2, jsonlite 2.0.0 and svglite 2.2.2. The examples require no Python or genomic command-line tools. Use an R build with Cairo support and the fonts described in the main README. Version numbers in contributor notes refer to the original module tests. Font files are excluded.

## Study checks

Validation focuses on the definition of each statistic, its denominator, the eligible observations and the exported values. Layout, palette and panel arrangement can vary. Synthetic checks cover the calculations that can be tested without study inputs.

| Panels | Evidence | Scope |
| --- | --- | --- |
| 2b,c | Rerun from the 47 reference-material summaries and family counts | The four precision and recall estimates and both family statistics agree with the proof. |
| 2d,e | Rerun from prepared PCA coordinates and expression RDS files | The WGBS scores and labels come from upstream. RNA PCA retained 23,636 genes from 140 samples in 29 batches. |
| 3a,b and S1 | Rerun from the prepared WGS tables. Both curve tables were independently rebuilt from 2,014 FastQC reports and matched the saved values. | The 1,007 included samples give medians of 43.57 for autosomal depth, 2.43% for alignment duplication and 144.37 Gb for yield. Distinguish this subset from the 1,008-person cohort. |
| 3c | Synthetic counts tested at AC 1, AC 2 and both frequency cut points | The manuscript totals do not uniquely specify the five counts by variant type. The example defines an explicit binning convention. Original bar heights remain unverified. |
| 3d,e | Counts, denominators and percentages checked using Table S2 | The first two function rows were interpreted as nonsynonymous and synonymous in that order, following the percentages in the text. Unlisted coding consequences were treated as Unknown. Table-derived percentages may differ from the proof graphic. |
| 4a,b | Study paired-end metrics | The 1,620 pairs of fqStat reports reproduced yield and Q30 metrics for 1,007 samples within floating-point precision. |
| 4c–i | Synthetic coverage, completeness, missingness, SD, annotation, overlap and methylation summaries | The ten study methylation tables were unavailable. The example checks arithmetic across panels. The original estimates for these panels have not been independently reproduced. |
| 5,6 | Study output comparisons during module preparation and synthetic regression tests | The workflow starts with supplied upstream tables and FastQC reports. See [panel definitions](transcriptome-qc/docs/figures.md). |

All six WGS annotation utilities were exercised on small synthetic inputs. The full VCF benchmark, genotype annotation commands and WGBS methylation analysis have undergone syntax checks only. Running them requires authorized inputs and external tools. A successful plot test does not establish raw-data reproducibility. No upstream alignment or transcript quantification software is bundled.

