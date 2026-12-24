# Input files

Supply the following two RDS files. Both names are case-sensitive.

| File | Required contents |
| --- | --- |
| `Quartet_Phase1_log2FPKM.rds` | Numeric matrix or data frame of log2 FPKM values, with genes in rows and sample IDs as column names. Store gene identifiers in row names. |
| `Quartet_Phase1_meta_log2FPKM.rds` | Sample metadata with the three columns below. Additional columns are ignored. |

| Column | Meaning |
| --- | --- |
| `id` | Unique, non-missing sample ID matching an expression column name. |
| `sample` | Reference material, one of `D5`, `D6`, `F7` or `M8`. |
| `lib` | Non-empty batch label. The plot supports up to 88 batches. |

Every expression column must have a matching metadata row. Metadata rows may appear in any order. The script uses expression values as supplied, so provide data already on the log2 scale.

PCA requires at least three samples and two genes after filtering. SNR requires at least two reference materials, at least one pair of samples from the same material and positive mean within-material distance.
