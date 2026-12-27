# Human STRING v12.0 data for PctsNet

The three `.xz.001`–`.xz.003` files form a single losslessly compressed copy of
`9606.protein.links.detailed.v12.0.txt` from [STRING](https://string-db.org/).
`pctsnet-ppi` joins and checks the three parts in a temporary directory, then
reads the table in blocks. No manual extraction or API calls are required.

The original analysis looked up the names of `protein1` and `protein2`
separately. The corresponding files, `protein_name1.RDS` and `protein_name2.RDS`,
contain partial mappings. An unresolved ID in either column excludes that row.
The script retains rows with `experimental > 0` and two TFs in the input list,
including repeated and reverse rows in their original order.

To use the archived [cell-line TF list](../cell_line/motif_TF_predict.RDS),
run the following command from the repository root with a new output path.

```bash
pctsnet-ppi --string-dir data/STRING_database --motif-rds data/cell_line/motif_TF_predict.RDS --out work/check/protein_protein.txt
```

Compare the result with [the archived network](../cell_line/protein_protein.txt).
For another dataset, generate its own TF list as described in
[step 5](../../README.md#5-match-motifs-to-jaspar-and-build-the-tf-interaction-network).
To supply an existing local copy of the table, add `--links FILE` (`.txt`, `.gz` or `.xz`).

The uncompressed table has SHA-256
`4587c8c1df62c91e2f6af06e6039e84579455e4a94cd44a96c89075ac19d6451`.
See [SHA256SUMS.txt](../SHA256SUMS.txt) for the individual files.
