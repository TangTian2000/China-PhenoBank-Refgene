# Input files for Figure 2b

Place the 47 hap.py summary CSV files in this directory, one for each high-quality sample retained after quality control.

The script also searches subdirectories. Keep one copy of each file and retain the original sample IDs in the filenames.

Use the filename pattern `Quartet_<material>_<sample suffix>.summary.csv`, for example `Quartet_D5_24.summary.csv`. The four material labels are `D5`, `D6`, `F7` and `M8`.

## Required columns

| Column | Expected values |
| --- | --- |
| `Type` | `SNP` or `INDEL` |
| `Filter` | `ALL` for the two rows used in the analysis |
| `METRIC.Precision` | Precision as a fraction from 0 to 1 |
| `METRIC.Recall` | Recall as a fraction from 0 to 1 |

Each file must contain exactly one SNP row and one INDEL row with `Filter = ALL`. Precision and recall in both rows must be finite. The script ignores other filters and additional columns.

## Batch assignments

The table maps figure labels to original batch identifiers.

| Label | Batch | Label | Batch |
| --- | --- | --- | --- |
| B1 | `1` | B7 | `21` |
| B2 | `1_b3` | B8 | `22` |
| B3 | `1_b4` | B9 | `23` |
| B4 | `18` | B10 | `24` |
| B5 | `19` | B11 | `1_FP200002519` |
| B6 | `20` | B12 | `1_FP200002514` |

The function `assign_batch()` normalizes recognized sequencing suffixes and aliases. It maps the D6 suffix `1_FP200002516` to B1. Two M8 assignments use the full sample ID.

| Sample ID | Figure label |
| --- | --- |
| `Quartet_M8_1_FP200002519_SP2106300603` | B11 |
| `Quartet_M8_1_FP200002519_SP2106300643` | B12 |

Inspect `sample_map` or `pairing` in R to verify the assignments.
