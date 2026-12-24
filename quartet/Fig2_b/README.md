# Figure 2b | SNP and INDEL precision and recall

[Fig2_b.R](Fig2_b.R) plots SNP and INDEL precision and recall across 12 batches of Quartet whole-genome sequencing data. The 47 hap.py summary files correspond to the 47 high-quality samples retained after quality control.

The script uses only rows with `Filter = ALL` for both the figure and the numerical summary.

## Run in R or RStudio

The script was tested with R 4.5.3, ggplot2 4.0.5 and scales 1.4.0. Install the packages once if needed.

```r
install.packages(c("ggplot2", "scales"))
```

Place the 47 [input files](data/README.md) directly in `data/`. The repository does not include the input data. Set the working directory to `Fig2_b/` and run the script.

```r
source("Fig2_b.R")
```

The script displays the four-panel figure and prints the summary in the console. Use `print(p_all)` to display the figure again. The script creates no files or directories.

To calculate the summary without opening a graphics window, run `Rscript Fig2_b.R` in a terminal. An optional argument selects an existing input directory, for example `Rscript Fig2_b.R ../hap.py`.

## Reading the results

Each colour identifies a reference material. The top panels show precision (dashed lines) and the bottom panels show recall (solid lines). SNPs appear on the left and INDELs on the right. The vertical axes show proportions. The four cutoff lines serve only as visual references and do not affect sample selection or the summary statistics.

For each metric and variant type, the script converts ALL values to percentages, averages the available samples within each batch and then calculates the mean and sample standard deviation (SD) of the 12 batch means. Each batch contributes equally.

| Panel | ALL cutoff | Mean ± SD across 12 batches |
| --- | ---: | ---: |
| SNP precision | 0.99 | 99.45% ± 0.10% |
| INDEL precision | 0.90 | 96.13% ± 0.41% |
| SNP recall | 0.98 | 99.55% ± 0.06% |
| INDEL recall | 0.90 | 96.41% ± 0.79% |

## Objects available in R

| Object | Contents |
| --- | --- |
| `sample_map`, `pairing` | Sample assignments and the batch-by-material table |
| `p_all`, `plot_data_all` | Final ALL figure and its plotting data |
| `pr_values_all` | Per-sample precision and recall from the ALL rows |
| `pr_batch_all` | Batch means in percent and sample counts for each mean |
| `pr_summary_all`, `pr_text_all` | Across-batch summary and the formatted results sentence |

## Export from the command line

Run `Rscript --vanilla Fig2_b.R INPUT_DIR OUTPUT_DIR` to save Figure 2b as PDF and PNG. The second argument enables file export.
