# Figure 2c | Mendelian consistency and twin reproducibility

[Fig2_c.R](Fig2_c.R) plots two measures of family consistency for the Quartet whole-genome sequencing (WGS) data across 12 batches. The upper panel shows Mendelian consistency for each child (D5 and D6). The lower panel shows the genotype-aware Jaccard index for each D5–D6 pair.

## F7 substitution in batch B10

Upstream quality control retained 47 high-quality samples across 12 batches. D5, D6 and M8 each had 12 retained samples, and F7 had 11. Batch B10 (original batch `24`) lacked a retained F7 sample.

The trio-based Mendelian consistency analysis used here requires genotype data from a child and both parents. Without an F7 sample in B10, neither child could form a complete trio within that batch. To retain both B10 estimates, we used a sample from the same father, F7, sequenced in B1 (original batch `1`, sample `Quartet_F7_1`). The mother (M8) and both children (D5 and D6) came from B10. Both B10 estimates therefore represent cross-batch trios.

The script calculates each B10 value from the counts for the corresponding cross-batch trio in `mendelian_counts.txt`. It identifies trios by the three reference labels because the numerical trio IDs depend on input order.

The other 22 trios use samples from the same batch. The 12-batch Mendelian summary includes the two B10 values. All 12 twin comparisons use D5 and D6 from the same batch, including B10.

## Run the analysis

The script was tested with R 4.5.3, ggplot2 4.0.5 and scales 1.4.0. Install the packages once if needed.

```r
install.packages(c("ggplot2", "scales"))
```

Place the two [input files](data/README.md) in the following locations. The repository contains code and documentation only.

```text
Fig2_c/
├── Fig2_c.R
└── data/
    ├── mendelian/
    │   └── mendelian_counts.txt
    └── twins_concordance_variants.txt
```

In R or RStudio, set the working directory to `Fig2_c/` and run the script.

```r
source("Fig2_c.R")
```

The script displays the final two-panel figure and prints the summary in the console. Interactive use creates no files or directories. To run the calculations without opening a graphics window, use `Rscript Fig2_c.R` in a terminal. An optional argument selects the input directory, for example `Rscript Fig2_c.R ../data`.

## Check the results

| R object | Contents |
| --- | --- |
| `p_cross` | Final Figure 2c with the two B10 trios. Use `print(p_cross)` to display it again. |
| `extra_mc` | Sample IDs, original trio IDs, counts and consistency estimates for B10. |
| `plot_cross` | All 36 plotted values. The two cross-batch records have `F7_replaced = TRUE`. |
| `p` and `plot_data` | Within-batch results before substitution. Both B10 Mendelian values are missing. |
| `family_batch_stats` and `family_summary` | Per-batch values and the summary across batches. |

## Calculations

- **Mendelian consistency.** For each trio, the default setting `MENDEL_SCOPE = "all"` uses `ngood / (ngood + nmerr)`. Each batch contributes the mean of its D5 and D6 trio values.
- **Twin reproducibility.** After selecting `PASS_DP20_GQ30`, the script retains one within-batch D5–D6 pair per batch. The default `TWINS_METRIC = "jaccard"` uses `GT_Match / (N_D5 + N_D6 - GT_Match)`. A genotype mismatch at a shared variant contributes two distinct elements to the union. The original script cites the [reproducibility method in Genome Biology (2023)](https://doi.org/10.1186/s13059-023-03109-2).
- **Across-batch summary.** Each of the 12 batches receives equal weight. The script computes the mean and sample standard deviation across batches. Both panels show proportions. The summary stores Mendelian consistency as a percentage and Jaccard as a proportion, then formats both as percentages in `Mean_SD`.

With the original inputs and default settings, the mean ± sample standard deviation was **99.41% ± 0.04%** for Mendelian consistency and **91.00% ± 1.56%** for twin reproducibility.

## Export from the command line

Run `Rscript --vanilla Fig2_c.R INPUT_DIR OUTPUT_DIR` to save Figure 2c as PDF and PNG. The second argument enables file export.
