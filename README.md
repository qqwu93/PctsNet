# PctsNet

[中文说明](README_zh.md) · [PCHi-C figures](#pchic-figures) · [Package versions](PACKAGE_VERSIONS.md) · [Preprocessing](#preprocessing) · [Installation](#install-and-verify) · [Earlier scripts](https://github.com/qqwu93/PctsNet/tree/e897e3145dbedd50935ede80df8646fc6ee289ac)

PctsNet clusters cells from single-cell ATAC-seq data and predicts cell type-specific cis-regulatory networks for each cluster.

![PctsNet workflow from scATAC-seq data and transcription factor interactions to cell clusters and peak interaction networks](workflow.png)

[Original workflow figure (TIFF)](workflow.tif)

| Example | Starting point | Goal |
|---|---|---|
| [Cell lines](#cell-line) | [Count matrix](data/cell_line/count_matrix.RDS) and [metadata](data/cell_line/metadata.tsv) | Prepare peak features, cluster cells and predict networks |
| [GM12878](#gm12878) | [Predicted pairs](data/GM12878/pairs_1.csv.gz) and [PCHi-C data](data/GM12878/PCHIC) | Evaluate an existing network using R |
| [Tamoxifen-resistant breast cancer · Figure 4](#cancer) | [Filtered ATAC matrix, cell embeddings, cluster labels and motif annotations](data/cancer) | UMAP, [sample composition](#cancer-composition), [differential accessibility in cluster 5](#cancer-differential-peaks), [TFs associated with differential peaks](#cancer-peak-tf), [word cloud and survival analysis](#cancer-recurrent-genes) |
| [PBMC 10K · Figure 5](#pbmc-10k) | [RNA matrix, embeddings, labels, markers and coordinates](data/pbmc_10k) | UMAP, [dot plot](#pbmc-dotplot), [differential expression](#pbmc-heatmap), [GO enrichment](#pbmc-go), [trajectory and pseudotime](#pbmc-trajectory), [GeneSwitches](#pbmc-geneswitches), [SCENIC](#pbmc-scenic), [regulon specificity](#pbmc-rss) and [CellOracle knockouts](#pbmc-celloracle) |

The examples are independent. For the PCHi-C comparison, skip directly to [GM12878](#gm12878).

<a name="preprocessing"></a>

## From a count matrix to cluster-specific peak interaction networks

Preprocessing requires [PctsNet](#install-and-verify), bedtools, HOMER with hg19, and MEME Suite. Run the steps in a single Bash session, starting at the repository root.

### 1. Filter the count matrix

Rows in `count_matrix.RDS` represent peaks and columns represent cells. This command calls [filter.R](pctsnet_preprocess/filter.R) and creates the working directory `work/`.

```bash
pctsnet-filter --counts data/cell_line/count_matrix.RDS --metadata data/cell_line/metadata.tsv --out work
```

The command writes `peak_filter.txt`, `count_matrix_filter.RDS` and `metadata_filter.tsv` to `work/`. The metadata table lists the retained cells in matrix column order. After filtering, enter the working directory.

```bash
cd work
```

### 2. Prepare BED intervals and extract peak sequences

Split each peak ID, such as `chr1:10292-10791`, into three tab-separated fields for chromosome, start and end.

```bash
sed 's/[:-]/\t/g' peak_filter.txt > peak.bed
```

This command only changes delimiters. It assumes zero-based, half-open BED coordinates and chromosome names without hyphens. The example uses the hg19 reference genome in FASTA format (`male.hg19.fa`).

```bash
bedtools getfasta -fi male.hg19.fa -bed peak.bed -fo peak_seq.txt
```

[bedtools getfasta](https://bedtools.readthedocs.io/en/latest/content/tools/getfasta.html) writes peak sequences in FASTA format to `peak_seq.txt` for the motif converter and FIMO.

### 3. Discover motifs with HOMER and convert them to MEME format

```bash
findMotifsGenome.pl peak.bed hg19 homer_result -len 8,10,12
```

[HOMER](https://homer.ucsd.edu/homer/ngs/peakMotifs.html) writes `homer_result/homerMotifs.all.motifs` in its native format. Convert this file to MEME format before using FIMO and Tomtom.

```bash
pctsnet-homer2meme --work-dir .
```

The [converter](pctsnet_preprocess/homer_to_meme.py) estimates background base frequencies from `peak_seq.txt`, numbers motifs in file order and writes `homerMotifs.all.meme`. Both commands below use this file so that their motif IDs agree.

### 4. Scan the peak sequences with FIMO

```bash
fimo --oc fimo_scan --parse-genomic-coord homerMotifs.all.meme peak_seq.txt
```

[FIMO](https://meme-suite.org/meme/doc/fimo.html) writes motif hits to `fimo_scan/fimo.tsv`. PctsNet matches the genomic positions of these hits to `peak.bed` to link peaks to motifs.

### 5. Match motifs to JASPAR and build the TF interaction network

Run these commands from `work/`.

```bash
JASPAR=../data/cell_line/JASPAR2022_CORE_vertebrates_non-redundant_v2.meme
tomtom --oc tomtom_result homerMotifs.all.meme "$JASPAR"
pctsnet-motif-tf --work-dir . --jaspar "$JASPAR"
```

[motif_TF_predict.R](pctsnet_preprocess/motif_TF_predict.R) reads [Tomtom](https://meme-suite.org/meme/doc/tomtom.html) matches from `tomtom_result/tomtom.tsv`, looks up each `Target_ID` in JASPAR and groups TF names by `Query_ID`. It saves the named list as `motif_TF_predict.RDS`. A query motif can match multiple TFs.

```bash
pctsnet-ppi --work-dir . --string-dir ../data/STRING_database
```

[stringdata_filter.R](pctsnet_preprocess/stringdata_filter.R) filters the [human STRING v12.0 interaction table](data/STRING_database) to pairs of candidate TFs with `experimental > 0`. It excludes pairs with an unmapped protein ID and writes the retained interactions to `protein_protein.txt`.

The cell-line example includes the [motif–TF mappings](data/cell_line/motif_TF_predict.RDS) and the [TF interaction network](data/cell_line/protein_protein.txt).

### 6. Link peaks to TFs and build 16-dimensional peak embeddings

Use the `protein_protein.txt` produced in step 5 and the same JASPAR database.

```bash
pctsnet-embed --work-dir . --jaspar "$JASPAR" \
  --ppi protein_protein.txt --out ../results_train
cd ..
```

The [preprocessing code](pctsnet_preprocess/stages.py) retains peaks with FIMO hits, trains 16-dimensional TF vectors using Node2Vec and sums the distinct TF vectors for each peak. Individual peaks without usable TF vectors receive a zero vector. The command stops if there are no usable matches anywhere in the dataset.

| File in `results_train/` | Contents |
|---|---|
| `count_matrix_filter2.RDS` | Count matrix restricted to peaks with motif hits |
| `peak_embedding.csv` | Peak ID and 16 features in matrix row order |
| `metadata_filter.tsv` | Cell labels in matrix column order, only if supplied in step 1 |

| Option | Purpose |
|---|---|
| `pctsnet-filter --min-peak 10 --min-cell 200` | Minimum original row and column sums, shown with defaults |
| `--matched-only` | Keep only peaks with a FIMO hit matching a JASPAR motif via Tomtom |
| `--save-links` | Also save `motif_to_TF.tsv` and `peak_TF.tsv.gz` |
| `--save-report` | Also save counts and software versions to `run.json` |

The output directory for `pctsnet-embed` must be new or empty.

### 7. Compute cell LSI coordinates with Signac

From the repository root, run the command below. [signac_to_python.R](pctsnet_preprocess/signac_to_python.R) reads `count_matrix_filter2.RDS` and `metadata_filter.tsv` from step 6. It computes LSI from counts alone and aligns the labels by cell ID.

```bash
pctsnet-lsi --data-dir results_train --out stages/lsi
```

The command writes only two files to `stages/lsi/`. Rows follow the cell order in the count matrix.

| File | Contents |
|---|---|
| `signac_reductions.csv` | Cell IDs and LSI coordinates for clustering |
| `signac_metadata.tsv` | Cell IDs and reference labels for evaluation |

Window construction reuses `results_train/count_matrix_filter2.RDS`. Skip this standalone step if you plan to run the full pipeline with `pctsnet-run`, which includes LSI.

### 8. Learn cell embeddings and cluster cells with Louvain

[cell_line.py](pctsnet_preprocess/cell_line.py) reads `signac_reductions.csv` and `signac_metadata.tsv` from step 7. The model learns 64-dimensional cell embeddings from the LSI coordinates and uses Louvain to cluster the cells. Reference labels are aligned by cell ID and used only for evaluation.

```bash
pctsnet-cells --data-dir stages/lsi --out stages/cells --device auto --seed 4500
```

With `--device auto`, the program uses a CUDA GPU when available and the CPU otherwise. Choose a new or empty output directory.

| File in `stages/cells/` | Contents |
|---|---|
| `cell_clusters.tsv` | Predicted cluster ID for each cell |
| `cell_embeddings.csv` | 64 embedding coordinates per cell |
| `cell_metrics.json` | Cluster count, settings and evaluation metrics including ARI, AMI and NMI |
| `cell_training.csv` | Total loss and individual loss terms by epoch |

Steps 9 and 10 both use the cell embeddings and predicted cluster assignments. The UMAP coordinates are used only for visualization.

### 9. Visualize cell clusters with UMAP

[plot_umap.R](pctsnet_preprocess/plot_umap.R) aligns `cell_embeddings.csv` and `cell_clusters.tsv` from step 8 with the cell IDs in `count_matrix_filter2.RDS` from step 6. Seurat computes UMAP using dimensions 2–30 of the learned cell embeddings. Colors and numbers indicate the predicted Louvain clusters.

```bash
Rscript --vanilla pctsnet_preprocess/plot_umap.R \
  results_train/count_matrix_filter2.RDS \
  stages/cells/cell_embeddings.csv stages/cells/cell_clusters.tsv \
  stages/figures/cellline_umap.pdf
```

The two cell files can also be supplied as a single directory, `stages/cells`. For the original CSV format, pass a headerless numeric `embedding.csv` and a `cluster.csv` with a `label` column. Rows without cell IDs must follow the column order of the count matrix.

**Cell-line example** · [Download the UMAP figure (PDF)](example/reference/cellline_umap.pdf)

<img src="example/reference/cellline_umap.png" alt="UMAP of cells colored by predicted Louvain cluster, with clusters labeled 0 through 4" width="480">

### 10. Combine cell and peak embeddings

[contact.py](pctsnet_preprocess/contact.py) aligns the filtered counts and peak embeddings from step 6 with `cell_embeddings.csv` and `cell_clusters.tsv` from step 8. Within each predicted cluster, it averages the embeddings of cells in which a given peak is accessible. A peak with no accessible cells in that cluster receives a zero vector before standardization.

```bash
pctsnet-contact --counts results_train/count_matrix_filter2.RDS \
  --cells-dir stages/cells --peak-embedding results_train/peak_embedding.csv \
  --out stages/combined
```

The program standardizes the two feature sets separately across peaks and concatenates them into 80 features per peak (64 cell-derived and 16 peak features). It saves the count submatrix and combined features for each cluster as `counts_<id>.npz` and `combined_<id>.pkl` in `stages/combined/`. The cluster ID comes from `cell_clusters.tsv`.

### 11. Construct genomic windows and distance weights

[slide_window_distance.py](pctsnet_preprocess/slide_window_distance.py) groups peaks by chromosome and places them into overlapping 500 kb windows at 250 kb intervals, using peak start coordinates.

```bash
pctsnet-windows --combined-dir stages/combined --out stages/windows
```

For each cluster, `stages/windows/` contains the feature matrices in `<id>_windows.pkl` and the corresponding distance weights in `<id>_distances.pkl`.

### 12. Predict a peak interaction network for each cluster

[peak_embedding_GCN_per_type.py](pctsnet_preprocess/peak_embedding_GCN_per_type.py) trains one VGAE per predicted cluster. All eligible windows within that cluster share the same model.

```bash
pctsnet-peaks --data-dir stages/windows --output-dir stages/networks \
  --cell-types all --device auto --seed 4500 --pairs-only
```

Each `stages/networks/pairs_<id>.csv.gz` file contains one network. The interaction score is the Pearson correlation between the learned peak embeddings. For an unordered peak pair present in multiple windows, PctsNet averages its scores across those windows.

| Column | Description |
|---|---|
| `peak1`, `peak2` | Genomic coordinates of the two peaks |
| `pearson` | Mean Pearson correlation, or `NA` if any contributing correlation is undefined |
| `n_windows` | Number of windows containing the pair |

Steps 13–14 use this file format to [compare a GM12878 network with PCHi-C and plot the results](#gm12878).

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
docker build -t pctsnet:0.2.2 .
docker run --rm pctsnet:0.2.2
```

<a name="cell-line"></a>

## Example 1. Cell-line clustering and network prediction

The pipeline reads `count_matrix_filter2.RDS` and `peak_embedding.csv` from the `results_train/` directory generated during [preprocessing](#preprocessing). Peak IDs must match in both files and follow the same order. The optional `metadata_filter.tsv` supplies labels for evaluation.

```bash
pctsnet-run --data-dir results_train --output-dir run --device auto --seed 4500
```

This command runs steps 7–8 and 10–12 together. Step 9 is a separate visualization.

| Output | Contents |
|---|---|
| `run/lsi/` | LSI coordinates and aligned cell labels when provided |
| `run/cells/` | Predicted clusters, cell embeddings and evaluation metrics |
| `run/windows/` | Per-cluster matrices and window inputs |
| `run/networks/pairs_<id>.csv.gz` | Peak pairs, Pearson scores and contributing window counts |
| `run/pipeline.json` | Run settings and network files |

<details>
<summary>Run individual stages or train TF vectors separately</summary>

```bash
pctsnet-node2vec --ppi work/protein_protein.txt --out tf_vectors.txt
pctsnet-lsi --data-dir results_train --out stages/lsi
pctsnet-cells --data-dir stages/lsi --out stages/cells --device auto --seed 4500
pctsnet-contact --counts results_train/count_matrix_filter2.RDS --cells-dir stages/cells --peak-embedding results_train/peak_embedding.csv --out stages/combined
pctsnet-windows --combined-dir stages/combined --out stages/windows
pctsnet-peaks --data-dir stages/windows --output-dir stages/networks --cell-types all --device auto --seed 4500 --pairs-only
```

Use `pctsnet-embed --help` and `pctsnet-run --help` for other input formats, device options and training settings.

</details>

<a name="gm12878"></a>

## Example 2. Evaluating GM12878 peak interactions against PCHi-C

### 13. Match predicted peak pairs to PCHi-C contacts

Run the following commands from the repository root with R, `data.table`, `GenomicRanges`, `IRanges`, `S4Vectors`, `dplyr`, `ggplot2` and `scales`. The example uses the [GM12878 network](data/GM12878/pairs_1.csv.gz), [PCHi-C contacts](data/GM12878/PCHIC/GSE81503_GM12878_PCHiC_merge_final_washU_text.txt.gz) and [compartment annotations](data/GM12878/PCHIC/GM12878_subcompartments_filter.bed).

```bash
NETWORK=data/GM12878/pairs_1.csv.gz
Rscript --vanilla example/GM12878/same_peak_pchic.R data/GM12878 results_gm12878 "$NETWORK"
Rscript --vanilla example/GM12878/odd2.R results_gm12878
Rscript --vanilla example/GM12878/fraction2.R results_gm12878
```

For a GM12878 network from step 12, set `NETWORK` to the corresponding `stages/networks/pairs_<id>.csv.gz` file. Check the cluster identity and genome assembly first. Use a new output directory for each network.

[`same_peak_pchic.R`](example/GM12878/same_peak_pchic.R) retains positive Pearson scores and reference contacts whose anchors share a compartment label. It matches anchors by overlap or by allowing a gap of 100, 500 or 1,000 bp. Both ends of a predicted pair must match the same reference contact in either orientation for the pair to count as supported.

| Output in `results_gm12878/` | Interpretation |
|---|---|
| `peak_match_summary.tsv` | Predictions and contacts retained after anchor matching |
| `support_summary.tsv` | [`odd2.R`](example/GM12878/odd2.R) reports the fraction of eligible predicted pairs supported by PCHi-C |
| `background_by_distance.tsv` | Support counts for other same-chromosome pairs of eligible peaks, grouped by distance |
| `fraction_summary.tsv` | [`fraction2.R`](example/GM12878/fraction2.R) reports the fraction of eligible PCHi-C contacts recovered by the network |

The default background counts are sufficient for plotting. Adding `--all-pairs` to `odd2.R` also saves individual background pairs and can require substantial memory.

### 14. Plot enrichment and coverage by genomic distance

```bash
Rscript --vanilla example/GM12878/figure_odd.R results_gm12878
Rscript --vanilla example/GM12878/figure_fraction.R results_gm12878
```

Both scripts use the 1,000 bp matching tolerance and write to `results_gm12878/fraction_odd/`.

| Script | PDF panels | Underlying counts and estimates |
|---|---|---|
| [`figure_odd.R`](example/GM12878/figure_odd.R) | Three panels of PCHi-C support odds ratios by Pearson score | `odds_by_distance.tsv` |
| [`figure_fraction.R`](example/GM12878/figure_fraction.R) | Four panels of the fraction of reference contacts recovered by PCHi-C score | `fraction_by_distance.tsv` |

Within each distance bin, the odds ratio compares positive predictions in a score group with the remaining eligible pairs outside the positive network. Each pair is counted once. A 0.5 correction is applied to each cell for the odds ratio and its 95% Wald interval. Coverage divides recovered contacts by all eligible reference contacts in the same distance and PCHi-C score group. An unsupported pair remains unconfirmed because PCHi-C coverage is incomplete.

The example above uses PCHi-C as the experimental reference. For [GM12878 RNAPII ChIA-PET data](data/GM12878/CHIA-PET/GSM1872887_GM12878_RNAPII_PET_clusters.txt), adapt the input parser and score bins to ChIA-PET, then follow the same steps to match peak pairs, calculate enrichment and coverage, and plot the results.

<a name="pchic-figures"></a>

### PCHi-C support for PctsNet predictions in GM12878

The [seven panels](example/GM12878/fraction_odd) show PctsNet enrichment and coverage by genomic distance. Select a preview to open the original PDF. For numerical estimates, use the tables generated in step 14.

**Odds ratios by predicted interaction score**

| 0 < r < 0.1 | 0.1 ≤ r < 0.2 | r ≥ 0.2 |
|---|---|---|
| [![Odds ratio · Group 1](example/GM12878/fraction_odd/preview/odd_PCHIC_1.png)](example/GM12878/fraction_odd/odd_PCHIC_1.pdf) | [![Odds ratio · Group 2](example/GM12878/fraction_odd/preview/odd_PCHIC_2.png)](example/GM12878/fraction_odd/odd_PCHIC_2.pdf) | [![Odds ratio · Group 3](example/GM12878/fraction_odd/preview/odd_PCHIC_3.png)](example/GM12878/fraction_odd/odd_PCHIC_3.pdf) |

**Fraction of PCHi-C contacts recovered by experimental score**

| Score ≤ 7 | 7 < score ≤ 10 |
|---|---|
| [![PCHi-C coverage · Score ≤ 7](example/GM12878/fraction_odd/preview/fraction_PCHIC_5.png)](example/GM12878/fraction_odd/fraction_PCHIC_5.pdf) | [![PCHi-C coverage · 7 < score ≤ 10](example/GM12878/fraction_odd/preview/fraction_PCHIC_8.png)](example/GM12878/fraction_odd/fraction_PCHIC_8.pdf) |

| 10 < score ≤ 20 | Score > 20 |
|---|---|
| [![PCHi-C coverage · 10 < score ≤ 20](example/GM12878/fraction_odd/preview/fraction_PCHIC_11.png)](example/GM12878/fraction_odd/fraction_PCHIC_11.pdf) | [![PCHi-C coverage · Score > 20](example/GM12878/fraction_odd/preview/fraction_PCHIC_20.png)](example/GM12878/fraction_odd/fraction_PCHIC_20.pdf) |

## Reproducing Figures 4 and 5

The following examples use precomputed results from the **tamoxifen-resistant breast cancer** dataset for Figure 4 and the **PBMC from a Healthy Donor-No Cell Sorting (10k)** dataset for Figure 5. You can run the plotting scripts without repeating preprocessing or model training.

<a name="cancer"></a>

## Example 3. Tamoxifen-resistant breast cancer analysis for Figure 4

### UMAP of predicted cell clusters

For this dataset, we provide only the [processed results](data/cancer) needed to recreate the plots below. [umap.R](example/cancer/umap.R) uses the cell order in the filtered ATAC matrix, computes UMAP from the cell embeddings and colors each cell by its saved cluster label.

Run the following command from the repository root in the `pctsnet` environment.

```bash
Rscript --vanilla example/cancer/umap.R \
  data/cancer/atac_filter.RDS \
  data/cancer/embedding.csv \
  data/cancer/cluster.csv \
  results_cancer/TT_pre_label.pdf
```

The script automatically joins and verifies `atac_filter.RDS.001` through `.004`. Keep the rows of both CSV files in the same order as the columns of the ATAC matrix.

[Original Figure 4 UMAP panel (PDF)](example/cancer/TT_pre_label.pdf) · Cell positions may vary across software environments. Cluster labels come directly from the supplied file.

<a href="example/cancer/TT_pre_label.pdf"><img src="example/cancer/TT_pre_label.png" alt="UMAP of predicted cell clusters in tamoxifen-resistant breast cancer" width="480"></a>

<a name="cancer-composition"></a>

### Sample composition within each cluster

[cluster_composition_bar.R](example/cancer/cluster_composition_bar.R) reads [cluster.csv](data/cancer/cluster.csv) in ATAC matrix column order. It identifies each sample from the cell ID prefix before the first underscore. Both plotting scripts use [read_atac.R](example/cancer/read_atac.R) to load the matrix from its four parts.

```bash
Rscript --vanilla example/cancer/cluster_composition_bar.R \
  data/cancer/cluster.csv \
  data/cancer/atac_filter.RDS \
  results_cancer/cluster_composition_bar.pdf
```

Each bar represents one cluster and sums to 100%. The colored segments show the fraction of cells from PT1, PT2, PT3, RT1, RT2 and RT3 within that cluster. [View the regenerated plot (PDF)](example/cancer/cluster_composition_bar.pdf).

<a href="example/cancer/cluster_composition_bar.pdf"><img src="example/cancer/cluster_composition_bar.png" alt="Percentage of cells from each of six samples within clusters 0 through 15" width="720"></a>

<a name="cancer-differential-peaks"></a>

### Differential chromatin accessibility in cluster 5

[differ_peaks.R](example/cancer/differ_peaks.R) selects cluster 5 and sums ATAC counts for each peak within each sample. It uses edgeR to compare three recurrent tumor samples (RT1–RT3) with three primary tumor samples (PT1–PT3). ChIPseeker annotates the two sets of enriched peaks separately using hg38 and a promoter window of 3 kb on either side of the transcription start site (TSS).

<details>
<summary>Install the additional Bioconductor packages for this step</summary>

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("edgeR", "statmod", "ChIPseeker",
                       "TxDb.Hsapiens.UCSC.hg38.knownGene", "org.Hs.eg.db"),
                     ask = FALSE, update = FALSE)
```

</details>

Run from the repository root. Use the same matrix and cluster labels as in the sample composition plot.

```bash
Rscript --vanilla example/cancer/differ_peaks.R \
  data/cancer/atac_filter.RDS \
  data/cancer/cluster.csv \
  results_cancer
```

The script writes three PDFs and two RDS tables to `results_cancer/`. Each table uses peak coordinates as row names. The supplied tables can also be used directly in downstream analyses.

| Peak set | Selection criteria | Peaks | Reference table |
|---|---|---:|---|
| Primary-enriched | FDR < 0.05 and log2 fold change < −1 | 243 | [cluster5_primary_peaks.RDS](data/cancer/cluster5_primary_peaks.RDS) |
| Recurrent-enriched | FDR < 0.05 and log2 fold change > 1 | 155 | [cluster5_recurrent_peaks.RDS](data/cancer/cluster5_recurrent_peaks.RDS) |

[Cluster 5 volcano plot (PDF)](example/cancer/cluster5_volcano.pdf) · Blue indicates primary-enriched peaks and red indicates recurrent-enriched peaks.

<a href="example/cancer/cluster5_volcano.pdf"><img src="example/cancer/cluster5_volcano.png" alt="Cluster 5 differential accessibility volcano plot" width="720"></a>

| [Genomic feature distribution](example/cancer/ChIPseeker_Annotation_Results1.pdf) | [Distance to the TSS](example/cancer/ChIPseeker_Annotation_Results2.pdf) |
|:---:|:---:|
| [![Genomic annotations of primary- and recurrent-enriched peaks](example/cancer/ChIPseeker_Annotation_Results1.png)](example/cancer/ChIPseeker_Annotation_Results1.pdf) | [![Peak distances upstream and downstream of the TSS](example/cancer/ChIPseeker_Annotation_Results2.png)](example/cancer/ChIPseeker_Annotation_Results2.pdf) |

<a name="cancer-peak-tf"></a>

### TFs associated with differential peaks in cluster 5 (Figure 4g)

[primary_recurrent_peak_TF.R](example/cancer/primary_recurrent_peak_TF.R) uses the two differential peak sets from the preceding step and two files from the earlier [preprocessing workflow](#preprocessing) for the breast cancer dataset. [peak_motif_have.RDS](data/cancer/peak_motif_have.RDS) lists the motifs detected in each peak by FIMO. [motif_TF_predict.RDS](data/cancer/motif_TF_predict.RDS) maps motifs to candidate transcription factors (TFs) using Tomtom matches to JASPAR.

Run from the repository root using the supplied peak tables.

```bash
Rscript --vanilla example/cancer/primary_recurrent_peak_TF.R \
  data/cancer/cluster5_primary_peaks.RDS \
  data/cancer/cluster5_recurrent_peaks.RDS \
  data/cancer/motif_TF_predict.RDS \
  data/cancer/peak_motif_have.RDS \
  results_cancer
```

The script exports the two top 20 TF lists used in Figure 4g to `results_cancer/`. We drew the two networks manually in Cytoscape using the corresponding lists. To import either TSV as a network, select `Source` and `Target` as the two node columns.

| Primary-enriched peaks · `primary_top20_TF.tsv` | Recurrent-enriched peaks · `recurrent_top20_TF.tsv` |
|:---:|:---:|
| ![TFs associated with primary-enriched peaks](example/cancer/different_peaks_TF_primary.png) | ![TFs associated with recurrent-enriched peaks](example/cancer/different_peaks_TF_recurrent.png) |

#### Peak–peak interaction outputs

When supplied with the primary and recurrent prediction networks, `primary_recurrent_peak_TF.R` also writes two **peak–peak interaction tables** to `results_cancer/`. Both outputs are available for download.

| Tumor group | Network input | Script output |
|---|---|---|
| Primary | `cluster_PT.RDS` | [primary_diff_peaks_interaction.RDS](data/cancer/primary_diff_peaks_interaction.RDS) |
| Recurrent | `cluster_RT.RDS` | [recurrent_diff_peaks_interaction.RDS](data/cancer/recurrent_diff_peaks_interaction.RDS) |

The script retains pairs with `Interaction > 0.2` and at least one endpoint among the group's motif-matched differential peaks.

<details>
<summary>Regenerate both RDS outputs from the original networks</summary>

The two original network files are separate inputs and are not included in the repository. With both files in the repository root, run the following command.

```bash
Rscript --vanilla example/cancer/primary_recurrent_peak_TF.R \
  data/cancer/cluster5_primary_peaks.RDS \
  data/cancer/cluster5_recurrent_peaks.RDS \
  data/cancer/motif_TF_predict.RDS \
  data/cancer/peak_motif_have.RDS \
  results_cancer cluster_PT.RDS cluster_RT.RDS
```

</details>

<a name="cancer-recurrent-genes"></a>

### Genes associated with interacting peaks in recurrent tumors

[recurrent_genes.R](example/cancer/recurrent_genes.R) reads [recurrent_diff_peaks_interaction.RDS](data/cancer/recurrent_diff_peaks_interaction.RDS) from the preceding step. It combines both ends of each interaction, removes duplicate peaks and annotates them with ChIPseeker using hg38 and a promoter window of ±3 kb around the transcription start site. It uses the same Bioconductor packages as the [differential peak analysis](#cancer-differential-peaks).

Run from the repository root with the supplied interaction table.

```bash
Rscript --vanilla example/cancer/recurrent_genes.R \
  data/cancer/recurrent_diff_peaks_interaction.RDS \
  results_cancer/recurrent_genes.csv
```

If you regenerated the interaction table, use `results_cancer/recurrent_diff_peaks_interaction.RDS` as the input. The output file, `recurrent_genes.csv`, contains one unique gene symbol per row in the `SYMBOL` column.

#### Word cloud representation of genes associated with interacting peaks

Open the **Word Cloud Analysis** web tool and import `recurrent_genes.csv` or paste the `SYMBOL` column without its header. Use the gene symbols as words, generate the word cloud and export the image. Each symbol occurs once in this list. Reproducing the original word sizes requires the original gene weights.

#### Overall survival analysis with GEPIA2

1. Open [GEPIA2 Survival Analysis](http://gepia2.cancer-pku.cn/#survival) and select **Survival Plots**.
2. Copy the gene symbols from `recurrent_genes.csv`, excluding the header, and enter them as a gene signature. Check which symbols GEPIA2 recognizes.
3. Select **Overall Survival**, choose the breast cancer cohort or subtype and set the high and low expression group cutoffs. Generate and download the Kaplan–Meier plot.

The CSV provides the gene symbols. Reproducing the original survival curve also requires the same [GEPIA2 gene signature](https://doi.org/10.1093/nar/gkz430), patient cohort and group cutoffs.

<a name="pbmc-10k"></a>
<a name="example-3-pbmc-10k-analyses-for-figure-5"></a>

## Example 4. PBMC 10K analyses for Figure 5

### UMAP of cell clusters

Run [umap.R](example/pbmc_10k/umap.R) from the repository root in the `pctsnet` environment. Seurat computes UMAP from all 64 dimensions of the supplied cell embeddings with `seed.use = 123`. Colors and numbers show the cluster labels in `clusters.csv`.

```bash
Rscript --vanilla example/pbmc_10k/umap.R \
  data/pbmc_10k/rna_filter.RDS \
  data/pbmc_10k/embedding.csv \
  data/pbmc_10k/clusters.csv \
  results_pbmc_10k/pbmc_10k_signac_umap_01.pdf
```

The two UMAP inputs, `embedding.csv` and `clusters.csv`, contain no cell IDs. Keep their rows in the same order as the columns of `rna_filter.RDS`. The embedding file has no header. The cluster file has one column named `x`.

[Original Figure 5 UMAP panel (PDF)](example/pbmc_10k/pbmc_10k_signac_umap_01.pdf) · Recomputing UMAP in another environment may change cell positions. Cluster labels come directly from the input file.

<a href="example/pbmc_10k/pbmc_10k_signac_umap_01.pdf"><img src="example/pbmc_10k/pbmc_10k_signac_umap_01.png" alt="PBMC 10K UMAP with clusters 0 through 7" width="480"></a>

<a name="pbmc-dotplot"></a>

### Marker gene expression across clusters

Run [dotplot.R](example/pbmc_10k/dotplot.R) with the same RNA count matrix and cluster labels used for the UMAP. The script reads the labels in matrix column order and uses normalized RNA expression.

```bash
Rscript --vanilla example/pbmc_10k/dotplot.R \
  data/pbmc_10k/rna_filter.RDS \
  data/pbmc_10k/clusters.csv \
  results_pbmc_10k/dotplot_markers_signac.pdf --figure5
```

`--figure5` selects the ten markers shown in the original panel, with `FCGR3A` labeled as `CD16`. Omit the flag to include `ZNF683` and `FCER1A` in the marker list.

Dot size shows the percentage of cells in each cluster expressing the gene. Color shows the log-transformed mean normalized expression. The plot omits dots with `log1p(mean normalized expression) < 0.42`, so a blank position can indicate low expression.

[Original Figure 5 dot plot (PDF)](example/pbmc_10k/dotplot_markers_signac.pdf)

<a href="example/pbmc_10k/dotplot_markers_signac.pdf"><img src="example/pbmc_10k/dotplot_markers_signac.png" alt="Expression of ten marker genes across PBMC 10K clusters 0 through 7" width="760"></a>

<a name="pbmc-heatmap"></a>

### Differential expression across clusters 0, 3 and 5

[View the R script](example/pbmc_10k/differential_expression.R) · [Open the original heatmap (PDF)](example/pbmc_10k/differential_expression.pdf)

<a href="example/pbmc_10k/differential_expression.pdf"><img src="example/pbmc_10k/differential_expression.png" alt="Heatmap of 30 marker genes across PBMC clusters 0, 3 and 5" width="900"></a>

Each column represents one cell. For each cluster, `FindAllMarkers()` compares its cells with the other two clusters. The heatmap shows the first ten positive markers per cluster with `avg_log2FC > 1`, in the order returned by Seurat.

**The heatmap and trajectory use the labels in [cluster.RDS](data/pbmc_10k/cluster.RDS).** The UMAP and dot plot use a different grouping in `clusters.csv`. Export the heatmap labels in RNA column order for the CSV input of the differential expression script.

```bash
Rscript --vanilla -e 'write.csv(data.frame(x = readRDS("data/pbmc_10k/cluster.RDS")$V1), "pbmc_heatmap_labels.csv", row.names = FALSE)'
Rscript --vanilla example/pbmc_10k/differential_expression.R \
  data/pbmc_10k/rna_filter.RDS \
  pbmc_heatmap_labels.csv \
  results_pbmc_10k/differential_expression.pdf
```

<a name="pbmc-go"></a>

### Gene Ontology enrichment across clusters 0, 3 and 5

[View the R script](example/pbmc_10k/GO_enrichment.R) · [Download the marker table](data/pbmc_10k/markers.RDS) · [Open the original heatmap (PDF)](example/pbmc_10k/GO_enrichment.pdf)

<a href="example/pbmc_10k/GO_enrichment.pdf"><img src="example/pbmc_10k/GO_enrichment.png" alt="Gene Ontology biological process enrichment heatmap for PBMC clusters 3, 5 and 0, from left to right" width="800"></a>

Start with the supplied `markers.RDS` to run this example independently of the differential expression step. The script uses all positive marker genes for each cluster and requires `clusterProfiler`, `org.Hs.eg.db`, `pheatmap`, `dplyr`, `tidyr` and `ggplot2`.

```bash
Rscript --vanilla example/pbmc_10k/GO_enrichment.R \
  data/pbmc_10k/markers.RDS \
  results_pbmc_10k/GO_enrichment.pdf
```

The heatmap combines the 20 Gene Ontology biological process terms with the lowest adjusted P values in each cluster. Colors show `−log10(adjusted P)` standardized within each row. Red indicates a higher score for that term relative to the other clusters. Results may vary with the annotation database version.

<a name="pbmc-trajectory"></a>

### Cell trajectory and pseudotime across clusters 0, 3 and 5

[trajectory_GeneSwitches.R](example/pbmc_10k/trajectory_GeneSwitches.R) · [Cluster labels](data/pbmc_10k/cluster.RDS) · [Cell coordinates](data/pbmc_10k/fa_coordinates.csv)

| [Cell trajectory (PDF)](example/pbmc_10k/clusters_trajectory.pdf) | [Pseudotime (PDF)](example/pbmc_10k/clusters_pseudotime.pdf) |
|---|---|
| [![Cells colored by cluster with the fitted Slingshot curve](example/pbmc_10k/clusters_trajectory.png)](example/pbmc_10k/clusters_trajectory.pdf) | [![Cells colored by pseudotime from purple to yellow](example/pbmc_10k/clusters_pseudotime.png)](example/pbmc_10k/clusters_pseudotime.pdf) |

Slingshot fits the black curve to the supplied coordinates, starting in cluster 3. The left panel shows clusters 3 (teal), 5 (purple) and 0 (coral). The right panel shows increasing pseudotime from dark purple to yellow.

Run the following command once from the repository root to generate these two panels and the four [GeneSwitches and expression panels](#pbmc-geneswitches) below. The script uses `Matrix`, `Seurat`, `viridisLite`, `fields`, `slingshot`, `SingleCellExperiment` and [GeneSwitches](https://github.com/SGDDNB/GeneSwitches).

```bash
Rscript --vanilla example/pbmc_10k/trajectory_GeneSwitches.R \
  data/pbmc_10k/rna_filter.RDS \
  data/pbmc_10k/cluster.RDS \
  data/pbmc_10k/fa_coordinates.csv \
  results_pbmc_10k/trajectory
```

Keep both inputs in their original order. The `V1` column in `cluster.RDS` follows the columns of the RNA matrix. The `x,y` rows in `fa_coordinates.csv` follow the same order after selecting clusters 0, 3 and 5. Neither file contains cell IDs.

<a name="pbmc-geneswitches"></a>

### LEF1 and RORA expression and gene switching along the trajectory

The [trajectory script](example/pbmc_10k/trajectory_GeneSwitches.R) overlays normalized RNA expression on the same cells and fitted curve. Each map uses its own color scale. The original PDFs are shown below. The script adds legends when regenerating the maps.

| [LEF1 expression (PDF)](example/pbmc_10k/expressiom_LEF1.pdf) | [RORA expression (PDF)](example/pbmc_10k/expressiom_RORA.pdf) |
|---|---|
| [![LEF1 expression along the PBMC trajectory](example/pbmc_10k/expressiom_LEF1.png)](example/pbmc_10k/expressiom_LEF1.pdf) | [![RORA expression along the PBMC trajectory](example/pbmc_10k/expressiom_RORA.png)](example/pbmc_10k/expressiom_RORA.pdf) |

GeneSwitches analyzes the two segments separately using pseudotime from the same Slingshot fit. Each point represents a gene. Its horizontal position indicates the estimated switching time. Points above the line represent genes switching on and those below it represent genes switching off. Distance from the line shows the model's pseudo-R².

| [Clusters 3 → 5 (PDF)](example/pbmc_10k/GeneSwitches_3_5_LEF1_RORA.pdf) | [Clusters 5 → 0 (PDF)](example/pbmc_10k/GeneSwitches_5_0_LEF1_RORA.pdf) |
|---|---|
| [![Gene switching in clusters 3 and 5](example/pbmc_10k/GeneSwitches_3_5_LEF1_RORA.png)](example/pbmc_10k/GeneSwitches_3_5_LEF1_RORA.pdf) | [![Gene switching in clusters 5 and 0](example/pbmc_10k/GeneSwitches_5_0_LEF1_RORA.png)](example/pbmc_10k/GeneSwitches_5_0_LEF1_RORA.pdf) |

For each segment, the script selects up to 30 surface protein genes and transcription factors combined, then adds genes from the top 30 across all gene types without duplicating entries. Downsampling and label placement can vary between runs.

<a name="pbmc-scenic"></a>

### Prepare inputs for a SCENIC loom file

[filter_barcode.R](example/pbmc_10k/SCENIC/filter_barcode.R) selects cells from clusters 0, 3 and 5 using the [RNA count matrix](data/pbmc_10k/rna_filter.RDS) and the [cluster labels](data/pbmc_10k/cluster.RDS) from the trajectory analysis. Keep the labels in RNA column order. Run from the repository root with the R package `Matrix` installed.

```bash
Rscript --vanilla example/pbmc_10k/SCENIC/filter_barcode.R \
  data/pbmc_10k/rna_filter.RDS \
  data/pbmc_10k/cluster.RDS \
  results_pbmc_10k/SCENIC
```

The script writes four files to `results_pbmc_10k/SCENIC/` for the subsequent loom creation step.

| Output | Contents | Destination in the loom file |
|---|---|---|
| `sub_rna.mtx` | Sparse RNA counts in Matrix Market format, with genes in rows and cells in columns | `/matrix` |
| `sub_genes.tsv` | One gene name per matrix row | `/row_attrs/Gene` |
| `sub_barcodes.tsv` | One cell barcode per matrix column | `/col_attrs/CellID` |
| `sub_cluster.csv` | One cluster label per cell, in barcode order | `/col_attrs/cluster` |

Read each annotation file as a single column without a header. Preserve the order of all three files and use the matrix without transposing it.

### Create the PBMC 10K loom file

[create_loom.py](example/pbmc_10k/SCENIC/create_loom.py) reads the four files above and stores the RNA counts, gene names, cell barcodes and cluster labels in a single loom file.

```bash
python -m pip install loompy==3.0.8
python example/pbmc_10k/SCENIC/create_loom.py \
  results_pbmc_10k/SCENIC/sub_rna.mtx \
  results_pbmc_10k/SCENIC/sub_genes.tsv \
  results_pbmc_10k/SCENIC/sub_barcodes.tsv \
  results_pbmc_10k/SCENIC/sub_cluster.csv
```

The output, `results_pbmc_10k/SCENIC/pbmc_10k.loom`, contains only cells from clusters 0, 3 and 5.

### Run SCENIC and score regulon activity

[SCENIC_pbmc.R](example/pbmc_10k/SCENIC/SCENIC_pbmc.R) runs GENIE3, builds co-expression modules, identifies motif-supported regulons and scores their activity with AUCell. Use a Linux R environment with [SCENIC](https://github.com/aertslab/SCENIC), AUCell, GENIE3, RcisTarget, SCopeLoomR, doParallel, doRNG and Rtsne. The analysis uses the human v9 motif annotations from RcisTarget.

Place both ranking files from the [human hg19 cisTarget archive](https://resources.aertslab.org/cistarget/databases/old/homo_sapiens/hg19/refseq_r45/mc9nr/gene_based/) in `cisTarget_databases/human/`. SCENIC starts with both databases and uses the 10 kb database for regulon inference.

- `hg19-500bp-upstream-7species.mc9nr.feather`
- `hg19-tss-centered-10kb-7species.mc9nr.feather`

The original SCENIC run named the filtered loom file `sub_pbmc_10k.loom`. Copy the file from the preceding step under that name, then run the analysis from the repository root.

```bash
work=results_pbmc_10k/SCENIC
cp "$work/pbmc_10k.loom" "$work/sub_pbmc_10k.loom"
Rscript --vanilla example/pbmc_10k/SCENIC/SCENIC_pbmc.R \
  "$work/sub_pbmc_10k.loom" cisTarget_databases/human "$work/SCENIC5" 8
```

For a Slurm run, replace the `Rscript` command with the [submission script](example/pbmc_10k/SCENIC/SCENIC_pbmc.sh).

```bash
sbatch example/pbmc_10k/SCENIC/SCENIC_pbmc.sh \
  "$work/sub_pbmc_10k.loom" cisTarget_databases/human "$work/SCENIC5"
```

Keep `SCENIC5/scenicOptions_step4_AUCell_score.rds` together with its `int/` directory. The options file points to the continuous activity scores in `SCENIC5/int/3.4_regulonAUC.Rds`.

<a name="pbmc-rss"></a>

### Regulon specificity across clusters 3, 5 and 0

[analysis.R](example/pbmc_10k/SCENIC/analysis.R) matches the AUCell scores to the cluster labels in the loom file by cell barcode. It calculates a regulon specificity score (RSS) for each cluster and excludes extended regulons from the plot. Run the command below with `ggplot2` and `hdf5r` installed in the SCENIC environment.

```bash
work=results_pbmc_10k/SCENIC
Rscript --vanilla example/pbmc_10k/SCENIC/analysis.R \
  "$work/SCENIC5/scenicOptions_step4_AUCell_score.rds" \
  "$work/sub_pbmc_10k.loom" "$work/rssPlot_regulon.pdf"
```

The script writes `results_pbmc_10k/SCENIC/rssPlot_regulon.pdf`. In the [reference figure (PDF)](example/pbmc_10k/SCENIC/rssPlot_regulon.pdf), larger dots and warmer colors indicate greater specificity for the indicated cluster.

<a href="example/pbmc_10k/SCENIC/rssPlot_regulon.pdf"><img src="example/pbmc_10k/SCENIC/rssPlot_regulon.png" alt="Regulon specificity scores for PBMC clusters 3, 5 and 0" width="580"></a>

<a name="pbmc-celloracle"></a>

### CellOracle simulations of LEF1 and RORA knockouts

[pbmc_LEF1_RORA.ipynb](example/pbmc_10k/celloracle/pbmc_LEF1_RORA.ipynb) fits a regulatory network for each of clusters 0, 3 and 5. It simulates the knockout of each gene separately and plots the predicted cell state shifts on the same ForceAtlas2 layout.

The notebook uses the four files from the [barcode filtering step](#pbmc-scenic) and the coordinates from the trajectory analysis. Keep the cell order unchanged. You can run this example as soon as the four files are available.

| Input directory | Files |
|---|---|
| `results_pbmc_10k/SCENIC/` | `sub_rna.mtx`, `sub_genes.tsv`, `sub_barcodes.tsv`, `sub_cluster.csv` |
| `data/pbmc_10k/` | [fa_coordinates.csv](data/pbmc_10k/fa_coordinates.csv) |

From the repository root, open the notebook in a Jupyter environment with CellOracle and Scanpy and run all cells in order. The reference run used Python 3.9.22 and CellOracle 0.20.0. CellOracle may download its human promoter network on first use.

```bash
jupyter lab example/pbmc_10k/celloracle/pbmc_LEF1_RORA.ipynb
```

The notebook writes both PDFs to `results_pbmc_10k/celloracle/`. Click either preview to open the original PDF.

| [LEF1 knockout](example/pbmc_10k/celloracle/quiver_LEF1_KO.pdf) | [RORA knockout](example/pbmc_10k/celloracle/quiver_RORA_KO.pdf) |
|:---:|:---:|
| [![Predicted cell state shifts after LEF1 knockout](example/pbmc_10k/celloracle/quiver_LEF1_KO.png)](example/pbmc_10k/celloracle/quiver_LEF1_KO.pdf) | [![Predicted cell state shifts after RORA knockout](example/pbmc_10k/celloracle/quiver_RORA_KO.png)](example/pbmc_10k/celloracle/quiver_RORA_KO.pdf) |

In the original PDFs, the legend markers use a different palette from the arrows. The arrows are coral for cluster 0, green for cluster 3 and blue for cluster 5. The notebook uses the arrow colors for the legend as well.
