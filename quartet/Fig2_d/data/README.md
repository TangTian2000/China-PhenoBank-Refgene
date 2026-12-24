# Figure 2d input

Place `Quartet_pcs_29w_HXDL_11Batch_47sample.csv` in this directory. The file uses **tabs** as separators despite the `.csv` extension. It has a header row and one row per sample. The input file is not included in this repository.

| Column | Contents |
| --- | --- |
| `0` | Numeric PC1 score |
| `1` | Numeric PC2 score |
| `Sample_id` | Sample identifier, for example `HXDL_W_P02_F7_2.cov` |

Keep the numeric column names unchanged. The script ignores additional score columns.

For the example identifier, `P02` is the batch and `F7` is the reference material. The four reference material labels are `D5`, `D6`, `F7` and `M8`. The script assigns shapes in sorted batch order. The original batches are `P01` to `P04` and `P06` to `P12`.
