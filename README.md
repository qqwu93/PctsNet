# PctsNet | Peak preprocessing

[中文运行说明](README_zh.md) · [Example inputs](example/) · [Expected outputs](example/reference/)

This package builds peak features for PctsNet. It accepts a peak-by-cell count
matrix, motif annotations, DNA sequences or saved FIMO hits, and a protein
interaction network. It produces separate files for the aligned count matrix,
the TFs associated with each peak, and a 16-dimensional vector for each
motif-positive peak.

The current `main` branch contains the preprocessing package only.
For cell clustering, peak interaction inference and the previous workflow,
see the [complete earlier code at e897e31](https://github.com/qqwu93/PctsNet/tree/e897e3145dbedd50935ede80df8646fc6ee289ac).

## Install and verify

Use Linux x86-64 for a fresh FIMO scan. Run the following commands in a
terminal. After cloning, run all other examples from the repository root.

```bash
git clone https://github.com/qqwu93/PctsNet.git
cd PctsNet
conda env create -n pctsnet-step1 -f environment.yml
conda activate pctsnet-step1
python -m pip install --no-build-isolation .
pctsnet-preprocess --help
bash example/run_demo.sh fixed
bash example/run_demo.sh trained
bash example/run_demo.sh fresh
python -m unittest discover -s tests -v
```

The fixed test uses planted hits and predefined vectors to check every output
value. The trained test fits Node2Vec using the same planted hits. The fresh
test launches MEME Suite FIMO and fits Node2Vec. A successful example ends
with a PASS message. All three should yield a 3-by-3 count matrix and 3-by-16
embeddings. The [expected counts and vector formulas](example/expected.tsv) and
[reference embedding](example/reference/peak_embedding.csv) are for the fixed
test. The synthetic data do not represent biological findings.

To run the fresh test in a container from this directory, use

```bash
docker build -t pctsnet-preprocess:0.1.2 .
docker run --rm pctsnet-preprocess:0.1.2
```

A precomputed run can also use Python 3.10–3.12 with `python -m pip install .`
and R with Matrix and data.table. An external FIMO installation is only needed
when scanning. Pass `--rscript` and `--fimo` if the programs are outside PATH.

## Train TF vectors only

Use a tab-separated file named `protein_protein.txt` with columns `protein1`
and `protein2`. The [three-edge example](example/protein_protein.txt) uses
synthetic identifiers. With the package installed, run

```bash
pctsnet-node2vec --ppi example/protein_protein.txt --out demo_vectors.txt
```

The first line will read `3 16` for this example. With your own network in
the current directory, run `pctsnet-node2vec` or `python node2vec.py`.
Both default to `protein_protein.txt`, `node2vec_embeddings.txt`, seed 4500
and one worker. Use `--out` to specify a new file for each run.

## Direct JASPAR scan

Each peak needs a DNA sequence. Supply a FASTA with peak IDs matching the
filtered count matrix, or replace `--peak-fasta peaks.fa` with
`--genome genome.fa` and supply its standard `genome.fa.fai` index. Confirm the
genome assembly and coordinates before scanning.

```bash
pctsnet-preprocess \
  --mode jaspar --counts count_matrix.RDS --metadata metadata.tsv \
  --motif-tf motif_TF.txt --motifs JASPAR2022_CORE_vertebrates_non-redundant_v2.meme \
  --peak-fasta peaks.fa --ppi protein_protein.txt \
  --seed 4500 --workers 1 --out results_jaspar
```

The [MEME file](https://meme-suite.org/meme/doc/meme-format.html) supplies
the nucleotide probability matrices. The three-column `motif_TF.txt` maps
IDs to TF names. Use the matching database release, including the motif
version suffix. [JASPAR](https://jaspar.elixir.no/downloads/) distributes
MEME-format profiles. The cell-line input uses 841 JASPAR 2022 vertebrate
CORE non-redundant profiles. Do not silently substitute a newer release.

For direct scans, the generated FASTA uses p1, p2, ... in the order of
`peak_filter.txt`. FIMO hits are assigned to the source peak, including
when peaks overlap. Use this mode for a new direct JASPAR analysis.
The original study used a different motif selection step.

## Study-compatible HOMER/Tomtom mode

Use the original 69 selected HOMER motifs and the corresponding Tomtom table.
Tomtom associates each HOMER Query_ID with JASPAR Target_ID entries. The
program takes all mappings in the supplied table and collapses duplicate TF
names per peak. No additional Tomtom threshold is imposed. The supplied PPI
is fixed. Neither HOMER discovery, Tomtom comparison nor PPI construction
is performed here.

```bash
pctsnet-preprocess \
  --mode homer --counts count_matrix.RDS --metadata metadata.tsv \
  --motif-tf motif_TF.txt --tomtom tomtom_cell_line/tomtom.tsv \
  --motifs homer_results/homerMotifs_biduishang.all_change.all_change \
  --peak-fasta peak_seq.txt --ppi protein_protein.txt \
  --seed 4500 --workers 1 --out results_homer
```

This branch runs FIMO with `--oc` and `--parse-genomic-coord` using the original
genomic FASTA headers. Genomic hits are matched by closed-interval overlap,
as in the historical GRanges script. To reproduce the saved results, replace
`--peak-fasta peak_seq.txt` with `--fimo-tsv fimo_scan/fimo.tsv` and add
`--tf-vectors node2vec_embeddings.txt`. Omitting `--tf-vectors` retrains
Node2Vec even when the scan is reused. Never assign a historical HOMER hit
table to the direct JASPAR mode. Reuse archived hits only for the original
peak set and sequence order.

### Launchers for a prepared study folder

Prepare your study folder separately. The launcher expects
`inputs/protein_protein.txt` alongside the other inputs for the selected mode.
The input directory is never modified.
Use a fresh output directory for each run.

| Command | Motif scan | TF vectors |
|---|---|---|
| `bash run_cell_line.sh inputs run1 jaspar` | Fresh JASPAR | Train |
| `bash run_cell_line.sh inputs run2 homer` | Fresh selected HOMER | Train |
| `bash run_cell_line.sh inputs run3 train` | Saved HOMER hits | Train |
| `bash run_cell_line.sh inputs run4 replay` | Saved HOMER hits | Saved |

For Docker, mount the inputs read-only and provide a writable output directory.

```bash
mkdir -p results
docker run --rm --user "$(id -u):$(id -g)" \
  -v "$PWD/inputs:/in:ro" -v "$PWD/results:/results" \
  pctsnet-preprocess:0.1.2 bash /opt/pctsnet-preprocess/run_cell_line.sh /in /results/jaspar jaspar
```

## Inputs and processing rules

- Counts must be finite, nonnegative, with unique row and column names.
  Both chr-start-end and chr:start-end are accepted. Default filters keep
  row sums at least 10 and column sums at least 200. Both are computed on
  the original matrix. These are sums of counts. Metadata is optional, keyed
  by the first column and reordered to match retained cells.
- The default coordinate convention for sequence input is zero-based,
  half-open (length end minus start), matching the archived peak FASTA.
  Use `--coordinates closed` for 1-based inclusive input. The table
  `peak.bed` preserves the original coordinate numbers, including in closed
  mode. For an indexed genome, use an uncompressed FASTA.
- The [FIMO command](https://meme-suite.org/meme/doc/fimo.html) uses the
  installed defaults unless `--threshold` or `--max-stored-scores` is
  supplied. Inspect `fimo.log` for warnings about stored hits. Options do
  not retroactively change precomputed TSVs. For large scans, allow for
  sufficient memory and disk space. Keep a copy of the run settings.
- The PPI file has a header, protein1 and protein2. Edges are unweighted and
  undirected. Reversed and duplicate edges collapse. Training uses 16
  dimensions, walk length 80, 10 walks per node, p = q = 1, skip-gram
  window 5, min_count 1 and five epochs. The default seed is 4500 and the
  default is one worker. The historical script used four workers without
  setting a seed. Retraining need not recover its coordinates. Use archived
  vectors for exact comparisons. The program checks the protein vocabulary.
  Explicitly supplied `--tf-vectors` files may contain 16 dimensions or
  the 128 dimensions of the historical archive. Replay keeps all archived
  columns. To obtain 16 dimensions from an older analysis, retrain on the PPI.
- TF names are compared literally, including case and composite names.
  A TF contributes at most once per peak. Peak vectors are sums of linked
  TF vectors. Peaks with no motif are discarded. A peak with hits but no
  matching TF vector remains in the matrix with an all-zero vector.
  The PPI limits which TFs contribute, including for a new JASPAR scan.

## Outputs

| File | Contents |
|---|---|
| count_matrix_filter.RDS, peak_filter.txt, peak.bed | Counts and peak coordinates after count filtering |
| metadata_filter.tsv | Optional, aligned cell metadata in R row-name format |
| scan.fa, fimo_scan/fimo.tsv, fimo.log | Present for new scans |
| no_motif_peaks_index.RDS, no_motif_peaks.RDS | Excluded 1-based filtered row indices and peak names |
| motif_to_TF.tsv | One row per motif and TF with a PPI inclusion flag |
| peak_TF.tsv.gz | One row per retained peak. Columns are peak, motif_ids, TFs, TFs_in_PPI. Lists use the pipe character. |
| node2vec_embeddings.txt | Word2Vec text vectors with a vocabulary size and dimension header |
| embedding_indices.tsv | One-based filtered peak and TF vector row numbers. Zero denotes an empty TF set. |
| count_matrix_filter2.RDS, count_matrix_filter2.csv | Final peak-by-cell matrix |
| peak_embedding.RDS, peak_embedding.csv | One row per peak in count matrix order, 16 features for new training |
| matrix_stats.tsv, R_versions.txt, run.json | Counts, versions, parameters and input/output checksums |

Read each CSV with `pandas.read_csv(path, index_col=0)`. The first column
is named peak. Use RDS for exact numeric comparisons. For the original
cell-line replay use `Rscript example/check_cell_line.R ORIGINAL_DIR REPLAY_DIR`.
The replay should retain 157,283 peaks and 549 cells, including 21
motif-positive peaks without a PPI vector. These counts are specific to
the historical scan. They do not define expected counts for direct JASPAR.
