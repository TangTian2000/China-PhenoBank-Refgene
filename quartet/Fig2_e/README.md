# Quartet whole-blood RNA expression PCA

[Fig2_e.R](Fig2_e.R) plots the first two principal components of log2 FPKM expression data. Each point represents one sample. Colour identifies the Quartet reference material and shape identifies the batch. Both legends appear to the right of the scatter plot.

## Run the analysis

The script was tested with R 4.5.3 and ggplot2 4.0.5. The only additional R package is ggplot2. To install it, run the following command in R.

```r
install.packages("ggplot2")
```

Place the two [input files](data/README.md) in `data/`. This repository does not include the input data. Set the working directory to the repository root and run the following command in R or RStudio.

```r
source("Fig2_e.R")
```

The plot appears in the R graphics window or the RStudio Plots pane. The ggplot object `p` remains available in the session. Run `print(p)` to display it again. The script does not create directories or save figures.

For a non-interactive check, run `Rscript Fig2_e.R` in a terminal. You can supply an input directory, for example `Rscript Fig2_e.R ../phase1`. This runs the calculation and reports the input counts without opening a plot window.

## Reading the plot

The axis labels give the variance explained by PC1 and PC2, rounded to whole percentages. The subtitle gives the signal-to-noise ratio (SNR) in decibels and the number of retained genes in parentheses.

## Calculation

1. Match metadata rows to expression columns by sample ID. Exclude genes with any non-finite value or zero variance.
2. Transpose the matrix and run `prcomp` with `center = TRUE` and `scale. = FALSE`.
3. For each pair of samples, calculate the squared difference on each of PC1 and PC2. Multiply each squared difference by that component's fraction of total variance across all components, then add the two terms.
4. Average these weighted squared distances over all pairs from different reference materials (signal) and over all pairs from the same material (noise). Count each unordered pair once. Report `10 * log10(signal / noise)`.

With the Phase 1 files used for validation, 23,636 genes remained across 140 samples and 29 batches. The figure shows PC1 (9%), PC2 (8%) and SNR = 22.4 (23,636).

## Export from the command line

Run `Rscript --vanilla Fig2_e.R INPUT_DIR OUTPUT_DIR` to save Figure 2e as PDF and PNG. The second argument enables file export.
