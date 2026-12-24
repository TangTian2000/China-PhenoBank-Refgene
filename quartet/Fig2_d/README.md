# Figure 2d | Quartet WGBS PCA

[Fig2_d.R](Fig2_d.R) plots the first two principal component scores from the Quartet whole-genome bisulfite sequencing (WGBS) dataset. Each point represents one sample. Colour indicates the reference material and shape indicates the batch. Both legends appear on the right of the same plot.

## Run in R or RStudio

The script was tested with R 4.5.3 and ggplot2 4.0.5. Install ggplot2 if needed.

```r
install.packages("ggplot2")
```

Place the [tab-delimited input file](data/README.md) in `data/`. Set the working directory to `Fig2_d/` and run the following command.

```r
source("Fig2_d.R")
```

The plot appears in the R graphics window or the RStudio Plots pane. Run `print(p)` to display it again. The script creates no output files or directories.

To check the input and build the plot object without displaying it, run `Rscript Fig2_d.R` from the same directory. An optional argument selects a different input directory, for example `Rscript Fig2_d.R ../data`.

## How to interpret the figure

The script reads precomputed scores from columns `0` and `1`. It extracts the batch and reference material from `Sample_id`. The original dataset contains 47 samples from four reference materials across 11 batches.

The following annotations are fixed values from the original plotting script. The script does not estimate them from the score table.

| Annotation | Supplied value | Displayed label |
| --- | ---: | --- |
| Signal-to-noise ratio | 26.5 | SNR = 26.5 |
| Variance explained by PC1 | 14.47% | PC1 (14%) |
| Variance explained by PC2 | 13.08% | PC2 (13%) |

These annotations apply to the original dataset. If you use a different score table, check the values before interpreting the plot.

## Export from the command line

Run `Rscript --vanilla Fig2_d.R INPUT_DIR OUTPUT_DIR` to save Figure 2d as PDF and PNG. The second argument enables file export.
