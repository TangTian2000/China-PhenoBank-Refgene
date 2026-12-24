# Figures 5 and 6 | Transcriptome quality control

This module belongs in the shared four-omics repository for *China PhenoBank-Refgene*. Figure 5 covers whole-blood RNA-seq. Figure 6 covers plasma extracellular RNA sequencing (exRNA-seq).

## Run the synthetic example

From this directory, run the following commands in a terminal with Rscript on the path.

```sh
Rscript -e "install.packages(c('ggplot2','scales','gtable','ragg','readxl'), repos='https://cloud.r-project.org')"
Rscript --vanilla run_figures.R --example
Rscript --vanilla tests/check_example.R
```

The first command is only needed for missing packages. Cairo PDF support is required. Arial was used for the original layout. Font substitutions can affect spacing. The example uses base R to generate 36 fictional participants in a temporary directory. It exercises the same parsing, sample selection, statistics and rendering functions as the study workflow. Its values cannot be used to recover or validate the paper's estimates.

- Open `results/example/Figure5/Figure5.pdf` or `results/example/Figure6/Figure6.pdf` for the composite figures. Each has a companion PNG.
- Add `--panels` to export individual panels. Figure 5f has three PCA views. Use `--figure 5` or `--figure 6` to run just one figure. The test above checks a run of both.
- The example yields 35 complete pairs for Figure 5. Figure 6 has 35 R1 reports and 34 processed profiles. The sets overlap for 33 participants, with one deliberately different read total. Inspect `audit.tsv` and `panel_counts.tsv`.
- To inspect the generated tables, run `source("examples/generate.R"); generate_example("inputs/example")` in R in a fresh directory within this module. The generator writes only synthetic records. The example uses a smaller histogram bin count and scales the sample and gene axes to its size.

## Run with authorized inputs

```sh
Rscript --vanilla run_figures.R --input /path/to/prepared-inputs --out /path/to/private-results
```

Use a new destination for each run. Existing output files with the same names will be replaced. Keep real inputs, outputs and any local ID conversion scripts outside the shared repository. Only use trusted RDS inputs. See [input formats](docs/inputs.md) for the required columns and file names and [panel definitions](docs/figures.md) for the statistical choices.

The analysis starts from FastQC reports, participant eligibility and annotations, and four collaborator-supplied sources: a whole-blood QC workbook, a gene count matrix, a log2FPKM matrix and seven batches of exceRpt output. Read alignment and quantification were performed upstream. The proof lists NGDC identifiers OMIX006455 for blood RNA-seq and OMIX006454 for plasma exRNA-seq. These identifiers do not establish access to every intermediate file required here. Follow the study's data access process.

## Code map

| File | Purpose |
| --- | --- |
| `run_figures.R` | Command-line interface and output directories |
| `R/fastqc.R` | Parse ZIPs or extracted reports, select read ends and preserve FastQC bins |
| `R/prepare_whole_blood.R` | Read provider metrics, count detected genes and compute PCA |
| `R/prepare_exrna.R` | Read three tables per batch and select one batch per participant |
| `R/assemble.R` | Join inputs by ID and calculate report coverage |
| `R/figure5.R`, `R/figure6.R`, `R/render.R` | Draw, measure and export figures and aggregate tables |
| `examples/generate.R`, `tests/check_example.R` | Generate synthetic inputs and check expected results |

Tested on Windows with R 4.6.1, ggplot2 4.0.3, gtable 0.3.6, scales 1.4.0, ragg 1.5.2 and readxl 1.5.0. The TSV example does not require readxl. Each run records its environment in `session.txt`. A different PCA implementation may flip the sign of either axis without changing explained variance.

## Archiving

This module has no independent release number or DOI. Cite the version of the complete four-omics repository archived for the article.
