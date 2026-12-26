# PctsNet

[English](README.md) · [软件包版本清单](PACKAGE_VERSIONS.md) · [安装和验证](#安装和验证) · [旧版完整脚本](https://github.com/qqwu93/PctsNet/tree/e897e3145dbedd50935ede80df8646fc6ee289ac)

PctsNet 使用单细胞 ATAC-seq 数据进行细胞聚类，为每个预测簇构建峰互作网络，并用峰嵌入之间的 Pearson 相关系数作为互作得分。

| 示例 | 输入 | 目的 |
|---|---|---|
| [cell_line 细胞系](#cell-line) | [计数矩阵](data/cell_line/count_matrix.RDS)和[细胞标签](data/cell_line/metadata.tsv) | 构建峰特征、聚类及预测互作网络 |
| [GM12878](#gm12878) | [预测峰对](data/GM12878/pairs_1.csv.gz)和 [PCHi-C 参考数据](data/GM12878/PCHIC) | 使用 R 评估已有网络 |

两个示例相互独立。如果只需评估预测互作，可直接阅读 [GM12878 示例](#gm12878)。

## 安装和验证

主程序使用 **Python 3.13.5** 和 **R 4.4.2**。[Node2Vec 0.5.0](environment-node2vec.yml) 在独立的 Python 3.12 环境中运行。下面的命令会将子环境的解释器路径保存到主环境中。

### 使用 Conda 安装（Linux x86-64）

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

使用 GPU 时，将安装 CPU 版 PyTorch 的命令换成适合服务器的 CUDA 版本。日常运行只需激活 `pctsnet`。如果已安装旧版，请参阅[升级说明](PACKAGE_VERSIONS.md#updating-an-existing-installation)。

### 验证安装

```bash
sha256sum -c data/SHA256SUMS.txt
bash example/run_pipeline_demo.sh demo
```

[示例脚本](example/run_pipeline_demo.sh)使用合成数据和预先保存的 Motif 命中记录检查完整流程。运行成功后显示 `PASS`。可参考[网络输出示例](example/reference/pearson_pairs_preview.csv)核对文件格式。

### 使用 Docker

CPU 镜像包含主环境、Node2Vec 和 FIMO。在仓库根目录执行以下命令即可构建镜像并运行示例。

```bash
docker build -t pctsnet:0.2.1 .
docker run --rm pctsnet:0.2.1
```

<a name="cell-line"></a>

## 示例一 · cell_line 细胞系的聚类与互作预测

`count_matrix.RDS` 的行为峰，列为细胞。`metadata.tsv` 的细胞 ID 应与矩阵列名对应。参考标签仅用于评估聚类结果。

### 准备输入

将仓库提供的文件复制到工作目录，并按所选模式补充对应的 Motif 文件和蛋白质互作网络。

```bash
mkdir -p inputs
cp data/cell_line/count_matrix.RDS data/cell_line/metadata.tsv inputs/
```

所有模式都需要在 `inputs/` 中提供 `motif_TF.txt` 和 `protein_protein.txt`。蛋白质互作文件的列名为 `protein1` 和 `protein2`。[启动脚本](run_cell_line.sh)还会根据模式读取下列文件。

| 模式 | 需要补充的文件 |
|---|---|
| `jaspar` | `JASPAR2022_CORE_vertebrates_non-redundant_v2.meme` 和 FASTA 格式的 `peak_seq.txt` |
| `homer` | `homer_results/homerMotifs_biduishang.all_change.all_change`、`tomtom_cell_line/tomtom.tsv` 和 `peak_seq.txt` |
| `train` | 沿用上述 HOMER Motif 和 Tomtom 表，用已有的 `fimo_scan/fimo.tsv` 替代 FASTA |
| `replay` | 在 `train` 输入的基础上提供 `node2vec_embeddings.txt`，用于核对历史预处理结果 |

请确保参考基因组、峰 ID 和 Motif 数据库版本一致。使用 Conda 并选择 `jaspar` 或 `homer` 模式重新扫描时，还需单独安装 FIMO。

```bash
conda create -y -n pctsnet-fimo -c conda-forge -c bioconda python=3.10 meme=5.5.2
export PATH="$PATH:$(conda run -n pctsnet-fimo which fimo | xargs dirname)"
```

### 运行流程

下面以复用 HOMER 命中结果、重新训练 16 维 TF 向量为例。可按需替换 `train`，每次运行请指定新的输出目录。

```bash
bash run_cell_line.sh inputs results_train train
pctsnet-run --data-dir results_train --output-dir run --device auto --seed 4500
```

如果已有峰 ID 对应的 `count_matrix_filter2.RDS` 和 `peak_embedding.csv`，只需在第二条命令中指定它们所在的目录。需要评估聚类时，可在该目录中提供 `metadata_filter.tsv`。

PctsNet 先使用 [Signac 进行 LSI 降维](pctsnet_preprocess/signac_to_python.R)，再进行[细胞聚类](pctsnet_preprocess/cell_line.py)。在每个簇内，程序将[峰特征与该峰可及的细胞嵌入均值拼接](pctsnet_preprocess/contact.py)，随后使用[簇内所有窗口共享的模型](pctsnet_preprocess/peak_embedding_GCN_per_type.py)预测互作。同一峰对在不同窗口中的得分取平均值。

| 输出 | 内容 |
|---|---|
| `results_train/run.json` | 预处理参数、软件版本与文件校验值 |
| `run/lsi/` | LSI 坐标和对齐后的计数矩阵 |
| `run/cells/` | 预测簇、细胞嵌入及评估指标 |
| `run/windows/` | 每个簇的子矩阵和窗口输入 |
| `run/networks/pairs_<id>.csv.gz` | 峰对、Pearson 得分及参与计算的窗口数 |
| `run/pipeline.json` | 运行参数和网络文件清单 |

<details>
<summary>分步运行或单独训练 TF 向量</summary>

```bash
pctsnet-node2vec --ppi inputs/protein_protein.txt --out tf_vectors.txt
pctsnet-lsi --counts results_train/count_matrix_filter2.RDS --metadata results_train/metadata_filter.tsv --out stages/lsi
pctsnet-cells --lsi stages/lsi/signac_reductions.csv --metadata stages/lsi/signac_metadata.tsv --out stages/cells
pctsnet-windows --counts stages/lsi/signac_counts.csv --cells-dir stages/cells --peak-embedding results_train/peak_embedding.csv --out stages/windows
pctsnet-peaks --data-dir stages/windows --output-dir stages/networks --cell-types all --device auto
```

使用 `pctsnet-preprocess --help` 和 `pctsnet-run --help` 查看输入格式、运行设备和训练参数。

</details>

<a name="gm12878"></a>

## 示例二 · 使用 PCHi-C 评估 GM12878 的预测互作网络

本示例使用仓库提供的 [GM12878 预测互作](data/GM12878/pairs_1.csv.gz)、[PCHi-C 实验互作](data/GM12878/PCHIC/GSE81503_GM12878_PCHiC_merge_final_washU_text.txt.gz)和[染色质分区注释](data/GM12878/PCHIC/GM12878_subcompartments_filter.bed)。仅需 R 和 `data.table`、`GenomicRanges`、`IRanges`、`S4Vectors`。在仓库根目录依次执行下列命令。

```bash
Rscript --vanilla example/GM12878/same_peak_pchic.R data/GM12878 results_gm12878
Rscript --vanilla example/GM12878/odd2.R results_gm12878
Rscript --vanilla example/GM12878/fraction2.R results_gm12878
```

| `results_gm12878/` 中的输出 | 含义 |
|---|---|
| `peak_match_summary.tsv` | 锚点匹配后保留的预测互作和参考互作 |
| `support_summary.tsv` | 符合条件的预测峰对中获得 PCHi-C 支持的比例 |
| `fraction_summary.tsv` | 符合条件的 PCHi-C 互作中被预测网络覆盖的比例 |

比较时保留 Pearson 得分为正的峰对，以及两端分区标签相同的参考互作。峰对两端必须匹配同一条实验互作，允许交换方向。PCHi-C 覆盖有限，未获支持的峰对仍有待验证。

如需构建同染色体背景，可在 `odd2.R` 命令末尾加上 `--all-pairs`。这一步可能占用较多内存。
