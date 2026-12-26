# PctsNet

[中文说明](README_zh.md) · [Installation](#install-and-verify) · [Synthetic test](example/run_pipeline_demo.sh) · [Earlier scripts](https://github.com/qqwu93/PctsNet/tree/e897e3145dbedd50935ede80df8646fc6ee289ac)

PctsNet clusters cells from single-cell ATAC-seq data and predicts a separate
peak interaction network for each cluster. The network score is the Pearson
correlation between learned peak representations.

## Two independent examples

| Example | Start here | What it demonstrates |
|---|---|---|
| [1. Cell lines](#cell-line) | [Count matrix](data/cell_line/count_matrix.RDS) and [cell metadata](data/cell_line/metadata.tsv) | Filter counts, prepare peak features, cluster cells and predict networks |
| [2. GM12878](#gm12878) | [Predicted peak pairs](data/GM12878/pairs_1.csv.gz) and [PCHi-C reference files](data/GM12878/PCHIC) | Check experimental support for a precomputed GM12878 network |

**For the PCHi-C comparison, go directly to [Example 2](#gm12878).** It requires
only R and the packages listed there. The two examples use different datasets.
The GM12878 predictions were supplied separately and do not come from the
cell-line matrix in Example 1.

The installation test below uses small synthetic inputs. Use
`sha256sum -c data/SHA256SUMS.txt` from the repository root to check the five
study files after cloning.

## Install and verify

The [Conda environment](environment.yml) and [Docker image](Dockerfile) use
**Python 3.13.5** and **R 4.4.2** for PctsNet. If you already have an older
`pctsnet` environment, use `conda env create -n pctsnet-313 -f environment.yml`
and `conda activate pctsnet-313` in place of the two Conda commands below.

Run the following commands from a Linux x86-64 terminal. The package keeps
its distribution name `pctsnet-preprocess` for compatibility. The `models`
extra installs clustering and peak prediction dependencies. For CPU training,
install the CPU build of PyTorch first. For CUDA, use a compatible CUDA build
in its place and check `torch.cuda.is_available()` before training.

```bash
git clone https://github.com/qqwu93/PctsNet.git
cd PctsNet
conda env create -f environment.yml
conda activate pctsnet
python --version
Rscript --version
python -m pip install --index-url https://download.pytorch.org/whl/cpu torch==2.7.1
python -m pip install --no-build-isolation '.[models]'
python -m pip check
bash example/run_pipeline_demo.sh demo
```

The demo generates synthetic counts for 120 peaks and 64 cells and uses simulated
FIMO-format hits. It trains 16-dimensional Node2Vec vectors and runs all later
stages. To keep this test small, it uses 10 LSI components, up to 160 cell epochs
and 3 peak epochs. It checks the submatrices, feature dimensions and Pearson
values against the window embeddings. A successful run prints `PASS`.
Each predicted cluster has 6,692 unique pairs, including 1,540 in both windows.
The number of clusters and exact scores can vary by device and library version.
The [example network preview](example/reference/pearson_pairs_preview.csv)
contains the first three single-window and first three two-window pairs from
cluster 0 in a synthetic CPU run of v0.2.0 (Signac 1.17.1 and PyTorch 2.7.1).
Use this preview to check the file format. The demo checks software behavior
and supplies no biological validation.

Additional checks from the repository root

```bash
python -m unittest discover -s tests -v
Rscript --vanilla tests/check_lsi.R
bash example/run_demo.sh fixed
bash example/run_demo.sh trained
```

The last two checks use a smaller preprocessing fixture. See the
[expected counts and vector formulas](example/expected.tsv) and
[reference embedding](example/reference/peak_embedding.csv). The three-peak
fixture is too small for the default peak model.

### Optional FIMO and Docker

Fresh motif scans require MEME Suite. Precomputed hit files do not require
FIMO. Only the separate MEME Suite 5.5.2 environment uses Python 3.10.
Keep the PctsNet environment active when adding FIMO to the path.

```bash
conda create -y -n pctsnet-fimo -c conda-forge -c bioconda python=3.10 meme=5.5.2
export PATH="$PATH:$(conda run -n pctsnet-fimo which fimo | xargs dirname)"
bash example/run_demo.sh fresh
```

Alternatively, give `pctsnet-preprocess` the full executable path with `--fimo`.
The CPU container runs the synthetic pipeline by default.

```bash
docker build -t pctsnet:0.2.1 .
docker run --rm pctsnet:0.2.1
```

<a name="cell-line"></a>

## Example 1. Cell-line clustering and network prediction

This workflow uses the **cell_line** dataset. The input
[count_matrix.RDS](data/cell_line/count_matrix.RDS) is a sparse matrix with
157,358 peaks in rows and 549 cells in columns. The row names in
[metadata.tsv](data/cell_line/metadata.tsv) match the cell IDs in column order.
Its five reference labels are HCT116, HeLa.S3, K562, PDX1 and PDX2.
These labels are used for evaluation. Louvain determines the number of clusters.

### Check the supplied inputs

Run this R snippet from the repository root. This check needs only the two
supplied files and the Matrix package.

```r
library(Matrix)
counts <- readRDS("data/cell_line/count_matrix.RDS")
meta <- read.delim("data/cell_line/metadata.tsv", row.names = 1, check.names = FALSE)
stopifnot(identical(dim(counts), c(157358L, 549L)),
          identical(colnames(counts), rownames(meta)))
table(meta$label)
```

To apply the initial count filters with the supplied inputs, use a new directory.

```bash
mkdir -p results_cell_line/filter
Rscript --vanilla pctsnet_preprocess/filter.R data/cell_line/count_matrix.RDS data/cell_line/metadata.tsv results_cell_line/filter 10 200
```

The two files cover the count-filtering step. The motif and network stages
also need matching motif definitions, a motif-to-TF table, peak sequences
or saved FIMO hits, and a study-specific protein network. See
[Prepare the inputs](#prepare-the-inputs) for the files required by each mode.
The three-protein network in `example/` is synthetic.

For a full run, copy the two supplied files into a working directory and add
the external resources for the selected mode. The following commands use
saved HOMER hits and train new 16-dimensional TF vectors. The launcher
includes count filtering, so the standalone filtering step above is optional.

```bash
mkdir -p inputs
cp data/cell_line/count_matrix.RDS data/cell_line/metadata.tsv inputs/
# Add the matching motif, Tomtom, FIMO and PPI files listed below.
bash run_cell_line.sh inputs results_train train
pctsnet-run --data-dir results_train --output-dir run --device auto --seed 4500
```

### Predict interactions from preprocessed data

Supply a directory containing `count_matrix_filter2.RDS` and a 16-feature
`peak_embedding.csv` with the peak ID in column one. Use the same peak IDs
in both files. Optional `metadata_filter.tsv` contains a cell ID and a label,
used only for evaluation. The R script also accepts the original write.table
row-name header. Pass `--no-metadata` to skip external labels. Use a new or
empty output directory.

```bash
pctsnet-run --data-dir results_train --output-dir run --device auto --seed 4500
```

The default runs all predicted clusters. Select a subset with `--cell-types 0 2`.
For larger datasets, `--pairs-only` skips the large per-window results pickle.
The model, logs, diagnostics and merged networks are still saved. Use
`pctsnet-run --help` for training, device and window settings.

#### Stages and defaults

1. [Signac LSI](pctsnet_preprocess/signac_to_python.R) runs TF-IDF, q10
   feature selection and SVD with seed 1234, up to 50 components. It exports
   the counts from the same filtered RDS. The original cell and peak IDs are preserved.
2. [Cell clustering](pctsnet_preprocess/cell_line.py) uses all exported LSI
   columns, a cell VGAE with 128 hidden and 64 latent features, and Louvain
   clustering on nonnegative cosine similarities. The default Louvain resolution
   is **1.2 for fewer than 1,000 cells** and **2.0 for 1,000 or more cells**,
   using the row count of the LSI matrix. Both `pctsnet-cells` and `pctsnet-run`
   accept an explicit `--resolution` to override this rule. Label-based
   ARI, AMI and NMI are reported only when metadata is supplied.
3. [Feature construction](pctsnet_preprocess/contact.py) splits columns by
   predicted cluster. For each peak, each cell with a positive count contributes
   its embedding once. The raw mean is zero when no cell in the cluster is
   accessible at that peak. The 64 cell features and the 16 peak features are
   separately standardized across peaks, aligned by peak ID and concatenated.
   The 80 columns enter chromosome-specific windows of 500 kb with a 250 kb
   step, using inclusive peak-start coordinates. Distance weights use
   `max(1, abs(start_i - start_j)) ** -0.75`. Windows with at least 10 peaks
   are saved and at least 31 are required for training by default.
4. [Peak interactions](pctsnet_preprocess/peak_embedding_GCN_per_type.py)
   trains one VGAE per cluster, sharing its parameters across all eligible
   windows in that cluster. Default seed 4500, batch size 32, maximum 5,000
   epochs and early stopping after 50 epochs without training loss improvement.
   The model restores its best training checkpoint. Graph and feature reconstruction
   are training objectives. Inference uses only Pearson correlations between
   latent peak vectors. Each unordered pair is averaged over windows in which
   it appears, without self-pairs. An undefined correlation in any contributing
   window gives `NA`. Negative and zero scores are retained.

Starting with v0.2.1, cell training accumulates the contrastive loss in
the original edge order. This takes longer and can change cluster assignments
relative to the batched reduction in v0.2.0. The default is one CPU thread.
For reproducibility, compare the ordered cell and LSI checksums, software
versions, seed, thread count, device and resolution in `cells/cell_metrics.json`.
The Louvain cluster count is learned from the data and can differ across
environments. Reference cell labels do not determine the cluster count.

Check cluster sizes before interpreting the networks. A singleton cluster is
retained with a warning. Tiny clusters may yield unstable results.

#### Outputs

| Path under the run directory | Contents |
|---|---|
| `lsi/signac_reductions.csv`, `lsi/signac_reductions.RDS` | Cells × LSI components |
| `lsi/signac_counts.csv`, `lsi/lsi_settings.txt` | Aligned counts and LSI settings |
| `cells/cell_clusters.tsv`, `cells/cell_embeddings.csv` | Cell IDs, predicted cluster IDs and latent coordinates |
| `cells/cell_training.csv`, `cells/cell_metrics.json` | Loss history, cluster count and optional label metrics |
| `windows/counts_<id>.npz` | Sparse peak-by-cell counts. Rows follow `peak_ids.tsv`, columns follow `cells_<id>.tsv` in the same folder |
| `windows/combined_<id>.pkl` | One row per peak, 64 + 16 standardized features |
| `windows/<id>_windows.pkl`, `windows/<id>_distances.pkl` | Window data frames and distance weights |
| `windows/windows.tsv`, `windows/cluster_summary.tsv` | Coordinates, cluster sizes and number of eligible training windows |
| `networks/pairs_<id>.csv.gz` | `peak1`, `peak2`, `pearson`, `n_windows` |
| `networks/model_<id>.pt`, `config_<id>.json`, `history_<id>.csv` | Per-cluster checkpoint, settings and epoch losses |
| `networks/results_<id>.pkl`, `metrics_<id>.csv` | Optional per-window results and Pearson diagnostics on held-out KNN edges |
| `pipeline.json` | Completed stages, settings and network file list |

Only load pickle files from trusted runs. The held-out graph metrics measure
internal graph recovery. Experimental validation requires separate reference data.

#### Run stages separately

These commands use a different directory from the one-command example.
Omit both metadata options when labels are unavailable.

```bash
pctsnet-lsi --counts results_train/count_matrix_filter2.RDS --metadata results_train/metadata_filter.tsv --out stages/lsi
pctsnet-cells --lsi stages/lsi/signac_reductions.csv --metadata stages/lsi/signac_metadata.tsv --out stages/cells
pctsnet-windows --counts stages/lsi/signac_counts.csv --cells-dir stages/cells --peak-embedding results_train/peak_embedding.csv --out stages/windows
pctsnet-peaks --data-dir stages/windows --output-dir stages/networks --cell-types all --device auto
```

For an existing trusted set of window files, only the last command is needed.
To replay a saved model for cluster 0, use the same windows and a new output directory.

```bash
pctsnet-peaks --data-dir stages/windows --output-dir replay_0 --cell-types 0 --checkpoint stages/networks/model_0.pt
```

### Prepare the inputs

The previous commands start from preprocessed files. To generate them from a raw
count matrix, use one of the scan modes below or the study launcher. The
preprocessing-only install is `python -m pip install .` with R packages Matrix
and data.table. Add Signac and SeuratObject before running LSI.

#### Train TF vectors only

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

On Python 3.13, the package uses NumPy 2.2.6, SciPy 1.15.3, Gensim 4.4.0
and node2vec 0.4.3. Python 3.10–3.12 retain the earlier dependency set,
including node2vec 0.5.0, which requires NumPy below 2. Both configurations
produce 16-dimensional vectors. Random walks can differ between versions
even with the same seed. Use the same environment or the same saved TF
vectors for comparisons across runs.

#### Direct JASPAR scan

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

#### Study-compatible HOMER/Tomtom mode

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

#### Launchers for a prepared study folder

Add the external resources to your working input directory. The launcher expects
`inputs/protein_protein.txt` alongside the other inputs for the selected mode.
The input directory is never modified.
Use a fresh output directory for each run.

| Command | Motif scan | TF vectors |
|---|---|---|
| `bash run_cell_line.sh inputs run1 jaspar` | Fresh JASPAR | Train |
| `bash run_cell_line.sh inputs run2 homer` | Fresh selected HOMER | Train |
| `bash run_cell_line.sh inputs run3 train` | Saved HOMER hits | Train |
| `bash run_cell_line.sh inputs run4 replay` | Saved HOMER hits | Saved |

To continue from saved hits with new 16-dimensional TF vectors, run
`pctsnet-run --data-dir run3 --output-dir analysis --device auto` after
the third command. The historical replay uses 128-dimensional TF vectors
and is for checking the archived preprocessing results only.

For Docker, mount the inputs read-only and provide a writable output directory.

```bash
mkdir -p results
docker run --rm --user "$(id -u):$(id -g)" \
  -v "$PWD/inputs:/in:ro" -v "$PWD/results:/results" \
  pctsnet:0.2.1 bash /opt/pctsnet-preprocess/run_cell_line.sh /in /results/jaspar jaspar
docker run --rm --user "$(id -u):$(id -g)" \
  -v "$PWD/results:/results" pctsnet:0.2.1 \
  pctsnet-run --data-dir /results/jaspar --output-dir /results/run --device cpu
```

### Inputs and processing rules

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

### Preprocessing outputs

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

<a name="gm12878"></a>

## Example 2. Evaluating GM12878 peak interactions against PCHi-C

The preceding analysis applies to **cell_line**. Here we use **GM12878** to
illustrate how to compare a predicted interaction network with promoter
capture Hi-C (PCHi-C). Start with the supplied predictions. No training,
FIMO scan, cell-line count matrix or GPU is required.

### Files supplied for GM12878

| File | Role |
|---|---|
| [pairs_1.csv.gz](data/GM12878/pairs_1.csv.gz) | 2,567,504 merged peak pairs from the supplied GM12878 network. The columns are `peak1`, `peak2`, `pearson` and `n_windows`. All score signs are retained. |
| [GSE81503 GM12878 contacts](data/GM12878/PCHIC/GSE81503_GM12878_PCHiC_merge_final_washU_text.txt.gz) | 88,667 PCHi-C rows before filtering, each with two genomic anchors and an experimental score |
| [GM12878 compartments](data/GM12878/PCHIC/GM12878_subcompartments_filter.bed) | Chromosome, BED start, end and compartment label for each interval |

### Run the comparison

Use the repository's [Conda environment](environment.yml) or an R environment
with `data.table`, `GenomicRanges`, `IRanges` and `S4Vectors`. Run the following
commands from the repository root with a fresh output directory. The first
command prepares the shared inputs for the two subsequent scripts.

```bash
Rscript --vanilla example/GM12878/same_peak_pchic.R data/GM12878 results_gm12878
Rscript --vanilla example/GM12878/odd2.R results_gm12878
Rscript --vanilla example/GM12878/fraction2.R results_gm12878
```

| Step | Result under `results_gm12878/` | What it measures |
|---|---|---|
| [Match anchors](example/GM12878/same_peak_pchic.R) | `peak_match_summary.tsv` and matched RDS files | Numbers of predictions and contacts retained when both endpoints have an eligible anchor match |
| [Check predictions](example/GM12878/odd2.R) | `support_summary.tsv` and `interaction_pearson_dt_matched_interaction.RDS` | Fraction of eligible predicted pairs supported by a single PCHi-C contact at each matching tolerance |
| [Check reference coverage](example/GM12878/fraction2.R) | `fraction_summary.tsv` and `interaction_pearson_PCHIC_matched1000_PctsNet.RDS` | Fraction of eligible PCHi-C contacts recovered by at least one predicted pair at 1,000 bp |

### Matching rules and interpretation

1. Keep finite positive Pearson scores and PCHi-C contacts with two assigned,
   identical compartment labels. Convert the BED starts to one-based positions
   by adding one. Keep the peak and PCHi-C coordinate numbers as supplied.
   If an anchor has several BED hits, use the last matching interval in file order.
2. Screen individual anchors at strict overlap (suffix `0`) and at
   `maxgap` values of 100, 500 and 1,000 bp. The 1,000 bp subsets define the
   eligible pairs and reference contacts for both directions of comparison.
3. The [pair matcher](example/GM12878/pchic_utils.R) uses GenomicRanges.
   Both ends must match the **same** contact, allowing either orientation.
   Each query row counts at most once, even when it has multiple matches.
   The matching gap is the tolerance between corresponding anchors across
   datasets. It does not limit the genomic span of an interaction.

The two fractions have different denominators. Coverage applies only to the
selected reference contacts. A prediction without PCHi-C support is unconfirmed
by this assay. PCHi-C coverage is incomplete and promoter-focused.

### Optional same-chromosome background

To reproduce the background construction, replace the `odd2.R` command above
with the following command **before** creating its output files.

```bash
Rscript --vanilla example/GM12878/odd2.R results_gm12878 --all-pairs
```

This enumerates all unordered same-chromosome pairs among eligible prediction
peaks. It can require substantial memory. It also writes
`interaction_pearson_df_combs_distance.RDS` and
`interaction_pearson_df_no_interaction.RDS`. A zero denotes the absence of a
retained positive prediction. It does not establish a biological negative.

For these inputs, intersecting the 1,000 bp matched IDs with all 87,456 unique
peak IDs in the supplied prediction file gives the same eligible peak set
as intersecting with the filtered GM12878_HL60 count-matrix row names. The
example therefore needs no additional count matrix. Recheck the peak universe
before applying this background definition to another dataset.
