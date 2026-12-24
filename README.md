# China PhenoBank-Refgene

Analysis and plotting code for the four-omics resource paper. Version 1.0.0 covers the data-driven panels listed below. The examples generate synthetic measurements locally from fixed seeds. Study data, reference databases and the manuscript are excluded.

## Run the examples

Use R with Cairo PDF support. Figure 4 also requires Arial and Arial MT Black, as checked by systemfonts. From the repository root run the following commands. The first command installs the plotting packages and is only needed once.

```sh
Rscript -e "install.packages(c('ggplot2','scales','gtable','ragg','readxl','systemfonts','jsonlite','svglite'), repos='https://cloud.r-project.org')"
Rscript --vanilla run.R --example
Rscript --vanilla tests/check_example.R
```

Look in `results/example/` for 18 PDF and PNG pairs. Figure 4 includes an SVG. Figures 2, 3 and S1 export individual panels. Figures 4, 5 and 6 export assembled figures. Figure 3d and 3e each have two outputs. Example outputs are for testing and teaching. They cannot establish the study estimates.

To rerun, choose a new output directory. The launcher rejects existing destinations. Use `--figure` to select one module. Figure 3 includes S1.

```sh
Rscript --vanilla run.R --example --figure 3 --out results/wgs-demo
Rscript --vanilla run.R --example --figure 6 --out results/exrna-demo
```

## Find a panel

| Manuscript | Module and input folder under the input root | Starting point | Output folder |
| --- | --- | --- | --- |
| 2b–e | [Quartet](quartet/README.md) · `quartet/` | WGS benchmark summaries, WGBS coordinates and whole-blood expression | Figure2 |
| 3a,b and S1a–d | [WGS QC](wgs/README.md) · `wgs/` | Sample metrics, quality by read position and pooled GC percentages | Figure3 |
| 3c–e | [WGS variants](wgs/README.md) · `wgs/` | Reconstructed plots from binned counts. Historical utilities are separate. | Figure3 |
| 4a–i | [WGBS](wgbs/README.md) · `wgbs/` | Paired-end QC and ten summary tables | Figure4 |
| 5 | [Whole blood](transcriptome-qc/docs/inputs.md) · `transcriptome/` | FastQC, eligibility, QC workbook, counts and log2FPKM | RNA/Figure5 |
| 6 | [Plasma exRNA](transcriptome-qc/docs/inputs.md) · `transcriptome/` | FastQC R1, eligibility and seven batches of exceRpt results | RNA/Figure6 |

No plotting scripts for Figures 1, 2a or 7 were supplied in these modules. See [transcriptome calculations](transcriptome-qc/docs/figures.md) and [validation status](VALIDATION.md) for the sample sets, evidence and remaining limitations.

## Authorized inputs

Keep study inputs and outputs outside the checkout. Each selected module reads its folder under the given root. To run all modules, omit `--figure`. Upstream analyses are separate and can require substantial resources. Only load trusted RDS and RData files.

```sh
Rscript --vanilla run.R --input /private/inputs --figure 4 --out /private/analysis/run4
Rscript --vanilla run.R --input /private/inputs --figure 5 --out /private/analysis/run5
```

The input layouts for Figures 2–4 can be inspected in `results/example/synthetic/`. For Figures 5–6 see [how to retain generated inputs](transcriptome-qc/README.md). Do not commit local results, participant keys, logs, intermediate tables or unpublished manuscript files.

## License and citation

The four modules share version 1.0.0. The code and accompanying documentation are available under the [MIT License](LICENSE). Access to study data and external databases is governed separately.

Please cite the software using the Zenodo DOI for the version you used. See [CITATION.cff](CITATION.cff) for the author and affiliation and [VALIDATION.md](VALIDATION.md) for the tested dependencies and scope of validation.

