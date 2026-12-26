# PctsNet

[中文说明](README_zh.md) · [Package versions](PACKAGE_VERSIONS.md) · [Installation](#install-and-verify) · [Earlier scripts](https://github.com/qqwu93/PctsNet/tree/e897e3145dbedd50935ede80df8646fc6ee289ac)

PctsNet clusters cells from single-cell ATAC-seq data and predicts a peak interaction network for each cluster. It scores peak pairs using the Pearson correlation between their learned representations.

| Example | Starting point | Goal |
|---|---|---|
| [Cell lines](#cell-line) | [Count matrix](data/cell_line/count_matrix.RDS) and [metadata](data/cell_line/metadata.tsv) | Prepare peak features, cluster cells and predict networks |
| [GM12878](#gm12878) | [Predicted pairs](data/GM12878/pairs_1.csv.gz) and [PCHi-C data](data/GM12878/PCHIC) | Evaluate an existing network using R |

The examples are independent. For the PCHi-C comparison, skip directly to [GM12878](#gm12878).

## Install and verify

PctsNet uses **Python 3.13.5** and **R 4.4.2**. [Node2Vec 0.5.0](environment-node2vec.yml) runs in a separate Python 3.12 environment. The setup below saves the path to that interpreter in the main Conda environment.

### Conda on Linux x86-64

```bash
git clone https://github.com/qqwu93/PctsNet.git
cd PctsNet
conda env create -f environment.yml
conda env create -f environment-node2vec.yml
conda env config vars set -n pctsnet PCTSNET_NODE2VEC_PYTHON="$(conda run -n pctsnet-node2vec python -c 'import sys; print(sys.executable)')"
conda activate pctsnet
python -m pip install --index-url https://download.pytorch.org/whl/cpu torch==2.7.1
python -m pip install --no-build-isolation '.[models]'
python -m pip check
pctsnet-node2vec --check
```

For GPU training, replace the CPU PyTorch installation with a compatible CUDA build. Keep `pctsnet` active for all commands. If upgrading, follow the [environment update instructions](PACKAGE_VERSIONS.md#updating-an-existing-installation).

### Check the installation

```bash
sha256sum -c data/SHA256SUMS.txt
bash example/run_pipeline_demo.sh demo
```

The [demo](example/run_pipeline_demo.sh) uses synthetic inputs and saved motif hits. It checks the full pipeline and prints `PASS` on success. See the [example output](example/reference/pearson_pairs_preview.csv) for the network format.

### Docker

The CPU image includes the main environment, Node2Vec and FIMO. Run these commands from the repository root to build the image and run the demo.

```bash
docker build -t pctsnet:0.2.1 .
docker run --rm pctsnet:0.2.1
```

<a name="cell-line"></a>

## Example 1. Cell-line clustering and network prediction

Rows of `count_matrix.RDS` represent peaks and columns represent cells. The cell IDs in `metadata.tsv` must match the matrix columns. Reference labels are used only for evaluation.

### Prepare the inputs

Copy the supplied files into a working directory. Add the study-specific motif files and protein interaction network for your chosen mode.

```bash
mkdir -p inputs
cp data/cell_line/count_matrix.RDS data/cell_line/metadata.tsv inputs/
```

All modes use `motif_TF.txt` and `protein_protein.txt` in `inputs/`. The PPI file must have headers `protein1` and `protein2`. The [launcher](run_cell_line.sh) expects the following additional files.

| Mode | Additional inputs |
|---|---|
| `jaspar` | `JASPAR2022_CORE_vertebrates_non-redundant_v2.meme` and `peak_seq.txt` in FASTA format |
| `homer` | `homer_results/homerMotifs_biduishang.all_change.all_change`, `tomtom_cell_line/tomtom.tsv` and `peak_seq.txt` |
| `train` | The HOMER motifs and Tomtom table above, plus saved `fimo_scan/fimo.tsv` in place of the FASTA |
| `replay` | The `train` inputs and saved `node2vec_embeddings.txt` for checking archived preprocessing results |

Use the same genome assembly, peak identifiers and motif release throughout. For fresh scans with `jaspar` or `homer`, install FIMO separately if using Conda.

```bash
conda create -y -n pctsnet-fimo -c conda-forge -c bioconda python=3.10 meme=5.5.2
export PATH="$PATH:$(conda run -n pctsnet-fimo which fimo | xargs dirname)"
```

### Run the pipeline

This example reuses saved HOMER hits and trains new 16-dimensional TF embeddings. Replace `train` with your chosen mode. Use fresh output directories.

```bash
bash run_cell_line.sh inputs results_train train
pctsnet-run --data-dir results_train --output-dir run --device auto --seed 4500
```

If you already have `count_matrix_filter2.RDS` and `peak_embedding.csv` with matching peak IDs, run only the second command with their directory. Include `metadata_filter.tsv` for label-based metrics.

PctsNet performs [Signac LSI](pctsnet_preprocess/signac_to_python.R) and [cell clustering](pctsnet_preprocess/cell_line.py). For each cluster, it [combines peak features with the mean embedding of accessible cells](pctsnet_preprocess/contact.py) and [trains a shared peak model across windows](pctsnet_preprocess/peak_embedding_GCN_per_type.py). Scores for repeated peak pairs are averaged across windows.

| Output | Contents |
|---|---|
| `results_train/run.json` | Preprocessing settings, software versions and checksums |
| `run/lsi/` | LSI coordinates and aligned counts |
| `run/cells/` | Predicted clusters, cell embeddings and evaluation metrics |
| `run/windows/` | Per-cluster matrices and window inputs |
| `run/networks/pairs_<id>.csv.gz` | Peak pairs, Pearson scores and contributing window counts |
| `run/pipeline.json` | Run settings and network files |

<details>
<summary>Run individual stages or train TF vectors separately</summary>

```bash
pctsnet-node2vec --ppi inputs/protein_protein.txt --out tf_vectors.txt
pctsnet-lsi --counts results_train/count_matrix_filter2.RDS --metadata results_train/metadata_filter.tsv --out stages/lsi
pctsnet-cells --lsi stages/lsi/signac_reductions.csv --metadata stages/lsi/signac_metadata.tsv --out stages/cells
pctsnet-windows --counts stages/lsi/signac_counts.csv --cells-dir stages/cells --peak-embedding results_train/peak_embedding.csv --out stages/windows
pctsnet-peaks --data-dir stages/windows --output-dir stages/networks --cell-types all --device auto
```

Use `pctsnet-preprocess --help` and `pctsnet-run --help` for other input formats, device options and training settings.

</details>

<a name="gm12878"></a>

## Example 2. Evaluating GM12878 peak interactions against PCHi-C

This example uses the supplied [GM12878 network](data/GM12878/pairs_1.csv.gz), [PCHi-C contacts](data/GM12878/PCHIC/GSE81503_GM12878_PCHiC_merge_final_washU_text.txt.gz) and [compartment annotations](data/GM12878/PCHIC/GM12878_subcompartments_filter.bed). It requires R with `data.table`, `GenomicRanges`, `IRanges` and `S4Vectors`. Run the scripts in order from the repository root.

```bash
Rscript --vanilla example/GM12878/same_peak_pchic.R data/GM12878 results_gm12878
Rscript --vanilla example/GM12878/odd2.R results_gm12878
Rscript --vanilla example/GM12878/fraction2.R results_gm12878
```

| Output in `results_gm12878/` | Interpretation |
|---|---|
| `peak_match_summary.tsv` | Predictions and contacts retained after anchor matching |
| `support_summary.tsv` | Fraction of eligible predicted pairs supported by PCHi-C |
| `fraction_summary.tsv` | Fraction of eligible PCHi-C contacts recovered by the predictions |

The comparison uses positive Pearson scores and reference contacts whose anchors share a compartment label. Both ends must match the same contact in either orientation. PCHi-C coverage is incomplete, so an unsupported pair remains unconfirmed.

For the optional same-chromosome background, add `--all-pairs` to the `odd2.R` command. This step can require substantial memory.
