# PctsNet
PctsNet: Single-cell analysis for cell type-specific cis-regulatory network prediction using graph neural networks, an end-to-end deep learning model for regulatory interaction inference from scATAC-seq data.


![PctsNet Workflow](workflow.jpg)

## Step 1. Preprocess a peak-by-cell matrix

The [preprocessing package](preprocessing/README.md) filters a count matrix,
links peaks to transcription factors with MEME Suite FIMO, and trains Node2Vec
on a supplied protein interaction network. It exports aligned counts and
16-dimensional peak vectors. Start with the [synthetic example](preprocessing/example/expected.tsv)
to check the interface without downloading study data.

```bash
conda env create -n pctsnet-step1 -f preprocessing/environment.yml
conda activate pctsnet-step1
python -m pip install --no-build-isolation ./preprocessing
bash preprocessing/example/run_demo.sh fixed
bash preprocessing/example/run_demo.sh trained
```

To train only the **16-dimensional TF vectors** from your own two-column
PPI file, run the following command from the repository root.

```bash
python node2vec.py --ppi protein_protein_zuizhong.txt --out node2vec_embeddings.txt --seed 4500 --workers 1
```

Use a new output path. The first line of the output gives the protein count
and the vector dimension. The complete pipeline sums unique TF vectors
per peak and writes `peak_embedding.csv`. See the
[English instructions](preprocessing/README.md) or
[中文运行说明](preprocessing/README_zh.md) for FIMO, Docker and archived inputs.

Use the dedicated preprocessing environment for this stage. The dependencies
below apply to the original downstream model scripts.


Installation

System Requirements

- Python Version >=3.8.0
- Hardware Architecture: x86_64
- Operating System: GNU/Linux or Windows or MacOS

Dependencies, PctsNet has the following dependencies:

- anndata==0.8.0
- dill==0.3.4
- matplotlib==3.5.1
- numpy==1.22.3
- pandas==1.4.2
- scipy==1.9.1
- seaborn==0.11.2
- scikit-learn==1.1.2
- torch==1.12.0
- torch-geometric==2.1.0.post1
- scanpy==1.9.1
- leidenalg==0.8.10
