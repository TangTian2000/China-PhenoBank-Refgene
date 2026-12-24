# Figure 2 · Reference materials

The four input subdirectories are [b](Fig2_b/data/README.md), [c](Fig2_c/data/README.md), [d](Fig2_d/data/README.md) and [e](Fig2_e/data/README.md). The folder names below are relative to the repository root.

```sh
Rscript --vanilla run.R --example --figure 2 --out results/quartet
Rscript --vanilla quartet/Fig2_c/Fig2_c.R /private/inputs/quartet/c /private/output/2c
```

| Panel | Method | Example design |
| --- | --- | --- |
| [2b](Fig2_b/README.md) | Precision and recall from the ALL rows in hap.py summaries | 47 files, two rows each |
| [2c](Fig2_c/README.md) | Mendelian consistency and genotype-aware twin Jaccard index | 3,168 count vectors indexed by trio and 144 twin pairs before batch selection |
| [2d](Fig2_d/README.md) | WGBS PC scores supplied by the analyst | 47 simulated coordinates in 11 batches |
| [2e](Fig2_e/README.md) | Expression PCA and weighted signal-to-noise ratio | 80 genes and 16 samples |

The WGS generator retains reference-material labels and batch exceptions required by the study mapping. Its measurements are simulated. The B10 trio substitution uses the B1 father. All twin comparisons remain within batch. The 2d study labels use the supplied SNR and variance percentages. The example suppresses these fixed labels. No WGBS PCA calculation is inferred from the two score columns.

## Optional WGS analysis

[benchmark.sh](benchmark.sh) adapts the original cluster jobs to a serial Bash workflow. It starts from an authorized VCF, a one-column LF-delimited list of 47 reference samples, an indexed GRCh38 FASTA, indexed truth calls, the matching high-confidence BED and an RTG SDF template. Contig names must already agree. The truth directory contains `LCL5.high.confidence.calls.vcf.gz` through `LCL8.high.confidence.calls.vcf.gz`, corresponding to D5, D6, F7 and M8. Use bcftools with the mendelian2 plugin, hap.py with vcfeval, Bash and awk. Local scheduler, cache and restart code was omitted.

```sh
bash tests/twins.sh
bash quartet/benchmark.sh cohort.vcf.gz reference_ids.txt GRCh38.fa truth regions.bed reference.sdf /private/new_quartet
```

The script creates b, c and a private work directory. It splits multiallelic calls and normalizes against the reference. The Mendelian plugin uses the joint call set and GRCh38 rules. Only the twin analysis filters to biallelic PASS SNVs and indels with DP at least 20 and GQ at least 30. Diploid non-reference genotypes are compared without phase. An identical duplicate is counted once and conflicting genotypes stop the run. The plotted index is GT matches divided by the sum of the two call counts minus GT matches. It differs from the stored union-site rate. See [2c](Fig2_c/README.md) for the complete definitions.

