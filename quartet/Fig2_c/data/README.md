# Input files for Figure 2c

Supply two text files under the input directory. Keep the original sample IDs and count columns. The script starts from the count tables after upstream batch quality filtering.

## `mendelian/mendelian_counts.txt`

Use the complete trio count file, including cross-batch combinations. A file restricted to within-batch trios omits both records required for B10.

Each whitespace-delimited `TRIO` row contains five fields in order.

```text
TRIO  <ID>  <child>  <father>  <mother>
```

Trio IDs must be unique and cover 1 through N. Provide one count row for each of `ngood`, `ngood_alt`, `nmerr`, `nmissing` and `nfail`. Each row starts with its name followed by N non-negative integer counts in trio ID order.

The original file contains 3,168 trio combinations. The analysis selects 22 within-batch trios and the two [B10 cross-batch trios](../README.md#f7-substitution-in-batch-b10) by sample ID. It uses the original trio IDs to retrieve counts.

## `twins_concordance_variants.txt`

Provide a whitespace-delimited table with a header. Each `Sample_Pair` joins one D5 and one D6 sample ID with `__VS__` in either order. The analysis uses rows with `Filter` equal to `PASS_DP20_GQ30`.

| Fields | Required column names |
| --- | --- |
| Pair and filter | `Sample_Pair`, `Filter` |
| Variant counts | `N_D5`, `N_D6`, `Total_Common`, `Only_D5`, `Only_D6`, `Total_Union` |
| Genotype counts | `GT_Match`, `GT_Mismatch` |
| Rates checked against counts | `Common_GT_Concordance`, `Union_GT_Reproducibility` |

## Batch labels

The script matches samples using original batch IDs. The order below determines the B1–B12 display labels.

| Figure label | Original batch | Figure label | Original batch |
| --- | --- | --- | --- |
| B1 | `1` | B7 | `21` |
| B2 | `1_b3` | B8 | `22` |
| B3 | `1_b4` | B9 | `23` |
| B4 | `18` | B10 | `24` |
| B5 | `19` | B11 | `1_FP200002519` |
| B6 | `20` | B12 | `1_FP200002514` |

The function `assign_batch()` normalizes the sample suffixes and applies the original D6 and M8 batch assignments. Inspect `map_m` and `map_t` in R to check individual assignments.
