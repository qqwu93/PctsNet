# Human STRING v12.0 data for PctsNet

PctsNet uses the human [STRING](https://string-db.org/) v12.0 interaction table
to construct the transcription factor (TF) network in
[step 5 of preprocessing](../../README.md#5-match-motifs-to-jaspar-and-build-the-tf-interaction-network).

| File | Contents |
|---|---|
| `9606.protein.links.detailed.v12.0.txt.xz.001`–`.003` | Three parts of the compressed interaction table, joined and verified automatically by `pctsnet-ppi` |
| `protein_name1.RDS` | STRING ID to protein name mapping for `protein1` |
| `protein_name2.RDS` | STRING ID to protein name mapping for `protein2` |

The [filtering script](../../pctsnet_preprocess/stringdata_filter.R) retains
interactions with `experimental > 0` when both proteins appear in the
[candidate TF list](../cell_line/motif_TF_predict.RDS). The mappings are partial,
so the script excludes rows with an unresolved ID in either column. The
[cell-line network](../cell_line/protein_protein.txt) preserves the original
row order, including duplicate and reverse pairs.

The uncompressed table has SHA-256
`4587c8c1df62c91e2f6af06e6039e84579455e4a94cd44a96c89075ac19d6451`.
See [SHA256SUMS.txt](../SHA256SUMS.txt) for the individual files.
