# PctsNet

[English](README.md) · [软件包版本清单](PACKAGE_VERSIONS.md) · [预处理](#preprocessing) · [安装和验证](#安装和验证) · [旧版完整脚本](https://github.com/qqwu93/PctsNet/tree/e897e3145dbedd50935ede80df8646fc6ee289ac)

PctsNet 使用单细胞 ATAC-seq 数据进行细胞聚类，为每个预测簇构建峰互作网络，并用峰嵌入之间的 Pearson 相关系数作为互作得分。

| 示例 | 输入 | 目的 |
|---|---|---|
| [cell_line 细胞系](#cell-line) | [计数矩阵](data/cell_line/count_matrix.RDS)和[细胞标签](data/cell_line/metadata.tsv) | 构建峰特征、聚类及预测互作网络 |
| [GM12878](#gm12878) | [预测峰对](data/GM12878/pairs_1.csv.gz)和 [PCHi-C 参考数据](data/GM12878/PCHIC) | 使用 R 评估已有网络 |

两个示例相互独立。如果只需评估预测互作，可直接阅读 [GM12878 示例](#gm12878)。

<a name="preprocessing"></a>

## 预处理 · 从计数矩阵生成峰嵌入

预处理需要 [PctsNet](#安装和验证)、bedtools、HOMER（含 hg19 数据）和 MEME Suite。从仓库根目录开始，在同一个 Bash 终端依次执行以下命令。

### 1. 过滤计数矩阵

`count_matrix.RDS` 的行为峰，列为细胞。下列命令调用 [filter.R](pctsnet_preprocess/filter.R)，生成新的工作目录 `work/`。

```bash
pctsnet-filter --counts data/cell_line/count_matrix.RDS --metadata data/cell_line/metadata.tsv --out work
```

该命令在 `work/` 中生成 `peak_filter.txt`、`count_matrix_filter.RDS` 和 `metadata_filter.tsv`。其中，`metadata_filter.tsv` 仅保留通过过滤的细胞，行顺序与过滤后矩阵的列顺序一致。过滤完成后，进入工作目录继续下一步。

```bash
cd work
```

### 2. 生成 BED 文件并提取峰序列

将 `chr1:10292-10791` 这样的峰 ID 拆成以制表符分隔的染色体、起点和终点三列。

```bash
sed 's/[:-]/\t/g' peak_filter.txt > peak.bed
```

此命令只更换分隔符。原始坐标应符合 BED 的左闭右开、起点从 0 计数的约定，且染色体名称不含连字符。本示例使用 FASTA 格式的 hg19 参考基因组（`male.hg19.fa`）。

```bash
bedtools getfasta -fi male.hg19.fa -bed peak.bed -fo peak_seq.txt
```

[bedtools getfasta](https://bedtools.readthedocs.io/en/latest/content/tools/getfasta.html) 将峰序列写入 FASTA 格式的 `peak_seq.txt`，供格式转换和 FIMO 使用。

### 3. 用 HOMER 发现 motif 并转换格式

```bash
findMotifsGenome.pl peak.bed hg19 homer_result -len 8,10,12
```

[HOMER](https://homer.ucsd.edu/homer/ngs/peakMotifs.html) 输出的 `homer_result/homerMotifs.all.motifs` 采用 HOMER 原生格式。使用 FIMO 和 Tomtom 前，先将其转换为 MEME 格式。

```bash
pctsnet-homer2meme --work-dir .
```

[转换程序](pctsnet_preprocess/homer_to_meme.py) 从 `peak_seq.txt` 计算背景碱基频率，按文件顺序为 motif 编号，生成 `homerMotifs.all.meme`。后面两个命令共用这个文件，保证 motif ID 一致。

### 4. 用 FIMO 扫描峰序列

```bash
fimo --oc fimo_scan --parse-genomic-coord homerMotifs.all.meme peak_seq.txt
```

[FIMO](https://meme-suite.org/meme/doc/fimo.html) 将 motif 的命中位置写入 `fimo_scan/fimo.tsv`。后续程序将这些位置与 `peak.bed` 对照，得到峰与 motif 的对应关系。

### 5. 用 Tomtom 匹配 JASPAR 并构建 TF 互作网络

在 `work/` 目录中运行下列命令。

```bash
JASPAR=../data/cell_line/JASPAR2022_CORE_vertebrates_non-redundant_v2.meme
tomtom --oc tomtom_result homerMotifs.all.meme "$JASPAR"
pctsnet-motif-tf --work-dir . --jaspar "$JASPAR"
```

[motif_TF_predict.R](pctsnet_preprocess/motif_TF_predict.R) 读取 [Tomtom](https://meme-suite.org/meme/doc/tomtom.html) 输出的 `tomtom_result/tomtom.tsv`，用 `Target_ID` 查找 JASPAR 中的 TF 名称，再按 `Query_ID` 分组，保存为 `motif_TF_predict.RDS`。每个查询 motif 可以对应多个 TF。

```bash
pctsnet-ppi --work-dir . --string-dir ../data/STRING_database
```

[stringdata_filter.R](pctsnet_preprocess/stringdata_filter.R) 从 [STRING v12.0 人类蛋白质互作表](data/STRING_database) 中筛选 `experimental > 0` 且两端均为候选 TF 的互作，排除任一端蛋白 ID 无法映射的记录，将结果写入 `protein_protein.txt`。

细胞系示例提供了 [motif 与 TF 的对应关系](data/cell_line/motif_TF_predict.RDS)和 [TF 互作网络](data/cell_line/protein_protein.txt)。

### 6. 生成峰与 TF 的对应关系及 16 维峰嵌入

下列命令使用第 5 步生成的 `protein_protein.txt`，并复用同一份 JASPAR 数据库。

```bash
pctsnet-embed --work-dir . --jaspar "$JASPAR" \
  --ppi protein_protein.txt --out ../results_train
cd ..
```

[预处理程序](pctsnet_preprocess/stages.py)保留有 FIMO 命中的峰，调用 Node2Vec 学习 16 维 TF 向量，再将每个峰对应的不同 TF 向量求和。单个峰没有可用的 TF 向量时，其嵌入为零向量。若整个数据集都没有可用的匹配，程序会报错。

| `results_train/` 中的文件 | 内容 |
|---|---|
| `count_matrix_filter2.RDS` | 保留有 motif 命中的峰后的计数矩阵 |
| `peak_embedding.csv` | 峰 ID 和 16 个特征列，行顺序与矩阵一致 |
| `metadata_filter.tsv` | 仅在第一步提供标签时生成，顺序与矩阵列一致 |

| 可选参数 | 作用 |
|---|---|
| `pctsnet-filter --min-peak 10 --min-cell 200` | 设置初筛时的最小行和、最小列和，所示为默认值 |
| `--matched-only` | 仅保留至少有一个命中 motif 能在 Tomtom 中匹配到 JASPAR 的峰 |
| `--save-links` | 额外保存 `motif_to_TF.tsv` 和 `peak_TF.tsv.gz` |
| `--save-report` | 额外保存含统计信息和软件版本的 `run.json` |

`pctsnet-embed` 的输出目录应为新目录或空目录。

### 7. 使用 Signac 进行 LSI 降维

回到仓库根目录后，运行以下命令。[signac_to_python.R](pctsnet_preprocess/signac_to_python.R) 读取第 6 步输出的 `count_matrix_filter2.RDS` 和 `metadata_filter.tsv`，按细胞 ID 对齐标签。只有计数矩阵参与降维。

```bash
pctsnet-lsi --data-dir results_train --out stages/lsi
```

该命令只在 `stages/lsi/` 中生成以下两个文件，行顺序与计数矩阵的细胞列顺序一致。

| 文件 | 内容 |
|---|---|
| `signac_reductions.csv` | 细胞 ID 和各 LSI 分量，供细胞聚类使用 |
| `signac_metadata.tsv` | 细胞 ID 和对应标签，供聚类评估使用 |

后续构建窗口时直接使用 `results_train/count_matrix_filter2.RDS`。如果使用 `pctsnet-run` 运行完整流程，可跳过这条单独的降维命令。

### 8. 训练细胞嵌入并进行 Louvain 聚类

[cell_line.py](pctsnet_preprocess/cell_line.py) 从第 7 步的输出目录读取 `signac_reductions.csv` 和 `signac_metadata.tsv`。模型使用 LSI 坐标学习 64 维细胞嵌入，再进行 Louvain 聚类。参考标签按细胞 ID 对齐，仅用于评估。

```bash
pctsnet-cells --data-dir stages/lsi --out stages/cells --device auto --seed 4500
```

`--device auto` 在 CUDA 可用时使用 GPU，否则使用 CPU。`stages/cells/` 应为新目录或空目录。

| `stages/cells/` 中的文件 | 内容 |
|---|---|
| `cell_clusters.tsv` | 每个细胞的预测簇编号 |
| `cell_embeddings.csv` | 每个细胞的 64 维嵌入 |
| `cell_metrics.json` | 簇数、聚类参数和 ARI、AMI、NMI 等评估指标 |
| `cell_training.csv` | 每轮的总损失及各项损失 |

后续构建峰互作网络时，使用前两个文件按预测簇划分细胞并计算峰特征。使用 `pctsnet-run` 时无需单独执行第 7、8 步。

### 9. 使用 UMAP 展示细胞聚类结果

[plot_umap.R](pctsnet_preprocess/plot_umap.R) 根据第 6 步生成的 `count_matrix_filter2.RDS` 中的细胞 ID，对齐第 8 步输出的 `cell_embeddings.csv` 和 `cell_clusters.tsv`。Seurat 使用细胞嵌入的第 2–30 维计算 UMAP 坐标。图中的颜色和数字表示 Louvain 预测的细胞簇。

```bash
Rscript --vanilla pctsnet_preprocess/plot_umap.R \
  results_train/count_matrix_filter2.RDS stages/cells stages/figures/cellline_umap.pdf
```

绘图结果保存为 `stages/figures/cellline_umap.pdf`。

**细胞系示例** · [下载 UMAP 图（PDF）](example/reference/cellline_umap.pdf)

<img src="example/reference/cellline_umap.png" alt="细胞系 UMAP 图，颜色和数字表示预测得到的 0 至 4 号细胞簇" width="480">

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

程序从[预处理](#preprocessing)生成的 `results_train/` 目录读取 `count_matrix_filter2.RDS` 和 `peak_embedding.csv`。两个文件的峰 ID 及排列顺序应一致。可选的 `metadata_filter.tsv` 仅用于基于标签的聚类评估。

```bash
pctsnet-run --data-dir results_train --output-dir run --device auto --seed 4500
```

PctsNet 先使用 [Signac 进行 LSI 降维](pctsnet_preprocess/signac_to_python.R)，再进行[细胞聚类](pctsnet_preprocess/cell_line.py)。在每个簇内，程序将[峰特征与该峰可及的细胞嵌入均值拼接](pctsnet_preprocess/contact.py)，随后使用[簇内所有窗口共享的模型](pctsnet_preprocess/peak_embedding_GCN_per_type.py)预测互作。同一峰对在不同窗口中的得分取平均值。

| 输出 | 内容 |
|---|---|
| `run/lsi/` | LSI 坐标和对齐后的细胞标签（如已提供） |
| `run/cells/` | 预测簇、细胞嵌入及评估指标 |
| `run/windows/` | 每个簇的子矩阵和窗口输入 |
| `run/networks/pairs_<id>.csv.gz` | 峰对、Pearson 得分及参与计算的窗口数 |
| `run/pipeline.json` | 运行参数和网络文件清单 |

<details>
<summary>分步运行或单独训练 TF 向量</summary>

```bash
pctsnet-node2vec --ppi work/protein_protein.txt --out tf_vectors.txt
pctsnet-lsi --data-dir results_train --out stages/lsi
pctsnet-cells --data-dir stages/lsi --out stages/cells --device auto --seed 4500
pctsnet-windows --counts results_train/count_matrix_filter2.RDS --cells-dir stages/cells --peak-embedding results_train/peak_embedding.csv --out stages/windows
pctsnet-peaks --data-dir stages/windows --output-dir stages/networks --cell-types all --device auto
```

使用 `pctsnet-embed --help` 和 `pctsnet-run --help` 查看输入格式、运行设备和训练参数。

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
