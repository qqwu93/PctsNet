# PctsNet

[English](README.md) · [PCHi-C 结果图](#pchic-figures) · [软件包版本清单](PACKAGE_VERSIONS.md) · [预处理](#preprocessing) · [安装和验证](#安装和验证) · [旧版完整脚本](https://github.com/qqwu93/PctsNet/tree/e897e3145dbedd50935ede80df8646fc6ee289ac)

PctsNet 使用单细胞 ATAC-seq 数据进行细胞聚类，为每个预测簇构建峰互作网络，并用峰嵌入之间的 Pearson 相关系数作为互作得分。

![PctsNet 工作流程，从单细胞 ATAC-seq 数据和转录因子互作信息到细胞聚类及峰互作网络预测](workflow.png)

[查看流程图原件（TIFF）](workflow.tif)

[细胞系](#cell-line) · [GM12878](#gm12878) · [他莫昔芬耐药乳腺癌（图 4）](#cancer) · [PBMC 10K（图 5）](#pbmc-10k)

<a name="preprocessing"></a>

## 从计数矩阵到各细胞簇的峰互作网络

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

第 9 步和第 10 步均使用细胞嵌入和预测簇标签。UMAP 坐标仅用于可视化。

### 9. 使用 UMAP 展示细胞聚类结果

[plot_umap.R](pctsnet_preprocess/plot_umap.R) 根据第 6 步生成的 `count_matrix_filter2.RDS` 中的细胞 ID，对齐第 8 步输出的 `cell_embeddings.csv` 和 `cell_clusters.tsv`。Seurat 使用细胞嵌入的第 2–30 维计算 UMAP 坐标。图中的颜色和数字表示 Louvain 预测的细胞簇。

```bash
Rscript --vanilla pctsnet_preprocess/plot_umap.R \
  results_train/count_matrix_filter2.RDS \
  stages/cells/cell_embeddings.csv stages/cells/cell_clusters.tsv \
  stages/figures/cellline_umap.pdf
```

也可以用目录 `stages/cells` 代替上述两个细胞文件。使用原始 CSV 格式时，依次传入无表头的数值矩阵 `embedding.csv` 和包含 `label` 列的 `cluster.csv`。不含细胞 ID 的文件必须按计数矩阵的列顺序排列各行。

**细胞系示例** · [下载 UMAP 图（PDF）](example/reference/cellline_umap.pdf)

<img src="example/reference/cellline_umap.png" alt="细胞系 UMAP 图，颜色和数字表示预测得到的 0 至 4 号细胞簇" width="480">

### 10. 拼接细胞嵌入与峰嵌入

[contact.py](pctsnet_preprocess/contact.py) 按细胞 ID 和峰 ID 对齐第 6 步的计数矩阵、峰嵌入与第 8 步的 `cell_embeddings.csv`、`cell_clusters.tsv`。对于每个预测簇中的每个峰，程序选取该峰可及的细胞，计算这些细胞的嵌入均值。若该簇内没有细胞在此峰上可及，则在标准化前将其均值向量设为零。

```bash
pctsnet-contact --counts results_train/count_matrix_filter2.RDS \
  --cells-dir stages/cells --peak-embedding results_train/peak_embedding.csv \
  --out stages/combined
```

程序分别对两组特征按列进行标准化，再将 64 维细胞嵌入均值与 16 维峰嵌入拼接为每个峰的 80 维特征。每个簇的计数子矩阵和拼接矩阵分别保存为 `stages/combined/` 下的 `counts_<id>.npz` 和 `combined_<id>.pkl`。其中 `<id>` 为 `cell_clusters.tsv` 中的预测簇编号。

### 11. 构建基因组滑动窗口和距离权重矩阵

[slide_window_distance.py](pctsnet_preprocess/slide_window_distance.py) 按染色体对峰进行分组，根据峰的起始坐标构建宽度为 500 kb、步长为 250 kb 的重叠窗口。

```bash
pctsnet-windows --combined-dir stages/combined --out stages/windows
```

每个簇的窗口特征矩阵和对应的距离权重矩阵分别保存为 `stages/windows/` 下的 `<id>_windows.pkl` 和 `<id>_distances.pkl`。

### 12. 预测每个细胞簇的峰互作网络

[peak_embedding_GCN_per_type.py](pctsnet_preprocess/peak_embedding_GCN_per_type.py) 为每个预测簇独立训练一个 VGAE 模型，同一簇内所有符合条件的窗口共享该模型。

```bash
pctsnet-peaks --data-dir stages/windows --output-dir stages/networks \
  --cell-types all --device auto --seed 4500 --pairs-only
```

每个簇的峰互作网络保存为 `stages/networks/pairs_<id>.csv.gz`。互作得分为两个峰的嵌入向量之间的 Pearson 相关系数。同一无向峰对出现在多个窗口时，取其在各窗口中得分的算术平均值。

| 列名 | 含义 |
|---|---|
| `peak1`、`peak2` | 两个峰的基因组坐标 |
| `pearson` | 平均 Pearson 相关系数，任一窗口的相关系数未定义时记为 `NA` |
| `n_windows` | 该峰对出现的窗口数 |

第 13–14 步使用这一格式的网络文件，[与 GM12878 的 PCHi-C 实验互作进行比较并绘图](#gm12878)。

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
docker build -t pctsnet:0.2.2 .
docker run --rm pctsnet:0.2.2
```

<a name="cell-line"></a>

## 示例一 · cell_line 细胞系的聚类与互作预测

程序从[预处理](#preprocessing)生成的 `results_train/` 目录读取 `count_matrix_filter2.RDS` 和 `peak_embedding.csv`。两个文件的峰 ID 及排列顺序应一致。可选的 `metadata_filter.tsv` 仅用于基于标签的聚类评估。

```bash
pctsnet-run --data-dir results_train --output-dir run --device auto --seed 4500
```

该命令依次执行第 7–8 步和第 10–12 步。第 9 步的 UMAP 可视化单独执行。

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
pctsnet-contact --counts results_train/count_matrix_filter2.RDS --cells-dir stages/cells --peak-embedding results_train/peak_embedding.csv --out stages/combined
pctsnet-windows --combined-dir stages/combined --out stages/windows
pctsnet-peaks --data-dir stages/windows --output-dir stages/networks --cell-types all --device auto --seed 4500 --pairs-only
```

使用 `pctsnet-embed --help` 和 `pctsnet-run --help` 查看输入格式、运行设备和训练参数。

</details>

<a name="gm12878"></a>

## 示例二 · 使用 PCHi-C 评估 GM12878 的预测互作网络

### 13. 将预测峰对与 PCHi-C 实验互作匹配

本示例使用仓库提供的 [GM12878 预测网络](data/GM12878/pairs_1.csv.gz)、[PCHi-C 实验互作](data/GM12878/PCHIC/GSE81503_GM12878_PCHiC_merge_final_washU_text.txt.gz)和[染色质分区注释](data/GM12878/PCHIC/GM12878_subcompartments_filter.bed)。需要 R 和 `data.table`、`GenomicRanges`、`IRanges`、`S4Vectors`、`dplyr`、`ggplot2` 和 `scales`。在仓库根目录依次执行下列命令。

```bash
NETWORK=data/GM12878/pairs_1.csv.gz
Rscript --vanilla example/GM12878/same_peak_pchic.R data/GM12878 results_gm12878 "$NETWORK"
Rscript --vanilla example/GM12878/odd2.R results_gm12878
Rscript --vanilla example/GM12878/fraction2.R results_gm12878
```

使用第 12 步生成的网络时，先确认哪个簇对应 GM12878，并核对参考基因组版本，再将 `NETWORK` 设为对应的 `stages/networks/pairs_<id>.csv.gz`。每个网络使用独立的新输出目录。

[`same_peak_pchic.R`](example/GM12878/same_peak_pchic.R) 保留 Pearson 得分为正的预测峰对，以及两端分区标签相同的 PCHi-C 互作。锚点匹配分别采用直接重叠和允许间隔 100、500、1,000 bp 四种条件。只有两个峰匹配到同一条实验互作的两端，才记为获得实验支持，允许交换方向。

| `results_gm12878/` 中的输出 | 含义 |
|---|---|
| `peak_match_summary.tsv` | 锚点匹配后保留的预测互作和参考互作 |
| `support_summary.tsv` | [`odd2.R`](example/GM12878/odd2.R) 统计符合条件的预测峰对中获得 PCHi-C 支持的比例 |
| `background_by_distance.tsv` | 将符合条件的峰在同一染色体内两两组合，排除正分预测峰对后，按距离统计背景峰对的实验支持情况 |
| `fraction_summary.tsv` | [`fraction2.R`](example/GM12878/fraction2.R) 统计符合条件的 PCHi-C 互作中被预测网络覆盖的比例 |

默认生成的背景计数即可用于绘图。在 `odd2.R` 命令末尾加上 `--all-pairs` 还会保存逐对明细，可能占用较多内存。

### 14. 按基因组距离绘制富集和覆盖率图

```bash
Rscript --vanilla example/GM12878/figure_odd.R results_gm12878
Rscript --vanilla example/GM12878/figure_fraction.R results_gm12878
```

两个绘图脚本均使用 1,000 bp 的锚点匹配容差，将结果保存至 `results_gm12878/fraction_odd/`。

| 脚本 | PDF 图 | 分组计数与计算结果 |
|---|---|---|
| [`figure_odd.R`](example/GM12878/figure_odd.R) | 按 Pearson 得分分组的 3 张 PCHi-C 支持优势比图 | `odds_by_distance.tsv` |
| [`figure_fraction.R`](example/GM12878/figure_fraction.R) | 按 PCHi-C 实验得分分组的 4 张参考互作覆盖率图 | `fraction_by_distance.tsv` |

在每个距离区间内，优势比衡量各 Pearson 得分组相对于背景峰对获得 PCHi-C 支持的富集程度。每个无向峰对只计一次，计算优势比及其 95% Wald 置信区间时，对四格表的每格加 0.5。覆盖率为同一距离和实验得分组中，被预测网络覆盖的参考互作数除以符合条件的参考互作总数。PCHi-C 的覆盖范围有限，未获支持的峰对仍有待验证。

以上示例以 PCHi-C 作为实验参考。使用 [GM12878 RNAPII ChIA-PET 数据](data/GM12878/CHIA-PET/GSM1872887_GM12878_RNAPII_PET_clusters.txt) 时，调整数据读取方式和得分分组后，即可按相同流程匹配峰对、计算富集程度和覆盖率并绘图。

<a name="pchic-figures"></a>

### GM12878 中 PCHi-C 对 PctsNet 预测互作的支持情况

以下 [7 张图](example/GM12878/fraction_odd)展示了不同基因组距离下 PctsNet 的互作富集程度和覆盖率。点击任意预览可打开原始 PDF，具体数值请参考第 14 步生成的结果表。

**按预测互作得分分组的优势比**

| 0 < r < 0.1 | 0.1 ≤ r < 0.2 | r ≥ 0.2 |
|---|---|---|
| [![优势比 · 第 1 组](example/GM12878/fraction_odd/preview/odd_PCHIC_1.png)](example/GM12878/fraction_odd/odd_PCHIC_1.pdf) | [![优势比 · 第 2 组](example/GM12878/fraction_odd/preview/odd_PCHIC_2.png)](example/GM12878/fraction_odd/odd_PCHIC_2.pdf) | [![优势比 · 第 3 组](example/GM12878/fraction_odd/preview/odd_PCHIC_3.png)](example/GM12878/fraction_odd/odd_PCHIC_3.pdf) |

**按实验得分分组的 PCHi-C 互作覆盖率**

| 得分 ≤ 7 | 7 < 得分 ≤ 10 |
|---|---|
| [![PCHi-C 覆盖率 · 得分 ≤ 7](example/GM12878/fraction_odd/preview/fraction_PCHIC_5.png)](example/GM12878/fraction_odd/fraction_PCHIC_5.pdf) | [![PCHi-C 覆盖率 · 7 < 得分 ≤ 10](example/GM12878/fraction_odd/preview/fraction_PCHIC_8.png)](example/GM12878/fraction_odd/fraction_PCHIC_8.pdf) |

| 10 < 得分 ≤ 20 | 得分 > 20 |
|---|---|
| [![PCHi-C 覆盖率 · 10 < 得分 ≤ 20](example/GM12878/fraction_odd/preview/fraction_PCHIC_11.png)](example/GM12878/fraction_odd/fraction_PCHIC_11.pdf) | [![PCHi-C 覆盖率 · 得分 > 20](example/GM12878/fraction_odd/preview/fraction_PCHIC_20.png)](example/GM12878/fraction_odd/fraction_PCHIC_20.pdf) |

## 复现图 4 和图 5

以下示例依次使用 **tamoxifen-resistant breast cancer（他莫昔芬耐药乳腺癌）** 和 **PBMC from a Healthy Donor-No Cell Sorting (10k)** 两个数据集的预计算结果，复现图 4 和图 5 中的相应子图。可直接运行绘图脚本，无需重新进行数据预处理或模型训练。

<a name="cancer"></a>

## 示例三 · 图 4 中的他莫昔芬耐药乳腺癌分析

### 预测细胞簇的 UMAP 图

对于该数据集，我们仅提供复现以下各图所需的[已处理结果](data/cancer)。[umap.R](example/cancer/umap.R) 按照过滤后 ATAC 矩阵中的细胞顺序，使用细胞嵌入计算 UMAP 坐标，并根据已保存的聚类标签为细胞着色。

在 `pctsnet` 环境中，从仓库根目录运行以下命令。

```bash
Rscript --vanilla example/cancer/umap.R \
  data/cancer/atac_filter.RDS \
  data/cancer/embedding.csv \
  data/cancer/cluster.csv \
  results_cancer/TT_pre_label.pdf
```

脚本会自动合并并校验 `atac_filter.RDS.001` 至 `.004` 四个分卷。两个 CSV 文件的行顺序须与 ATAC 矩阵的列顺序一致。

[图 4 的 UMAP 原图（PDF）](example/cancer/TT_pre_label.pdf) · 在其他软件环境中重新计算 UMAP 时，细胞位置可能有所变化。聚类标签直接取自提供的文件。

<a href="example/cancer/TT_pre_label.pdf"><img src="example/cancer/TT_pre_label.png" alt="他莫昔芬耐药乳腺癌数据的预测细胞簇 UMAP 图" width="480"></a>

<a name="cancer-composition"></a>

### 各细胞簇的样本组成

[cluster_composition_bar.R](example/cancer/cluster_composition_bar.R) 按 ATAC 矩阵的列顺序读取 [cluster.csv](data/cancer/cluster.csv) 中的聚类标签，并将细胞 ID 中第一个下划线前的部分作为样本名。两个绘图脚本均通过 [read_atac.R](example/cancer/read_atac.R) 自动读取矩阵的四个分卷。

```bash
Rscript --vanilla example/cancer/cluster_composition_bar.R \
  data/cancer/cluster.csv \
  data/cancer/atac_filter.RDS \
  results_cancer/cluster_composition_bar.pdf
```

每根柱子代表一个细胞簇，各色块表示来自 PT1、PT2、PT3、RT1、RT2 和 RT3 的细胞在该簇中的占比，合计为 100%。[查看根据当前数据重绘的柱状图（PDF）](example/cancer/cluster_composition_bar.pdf)。

<a href="example/cancer/cluster_composition_bar.pdf"><img src="example/cancer/cluster_composition_bar.png" alt="第 0 至 15 簇中来自六个样本的细胞占比" width="720"></a>

<a name="cancer-differential-peaks"></a>

### 第 5 簇的染色质差异可及性分析

[differ_peaks.R](example/cancer/differ_peaks.R) 筛选第 5 簇的细胞，在每个样本内按峰汇总 ATAC 计数，再用 edgeR 比较 3 个复发肿瘤样本（RT1–RT3）与 3 个原发肿瘤样本（PT1–PT3）。随后使用 ChIPseeker 和 hg38 注释数据库分别注释两组富集峰，将转录起始位点（TSS）上下游各 3 kb 设为启动子区域。

<details>
<summary>安装本步骤所需的额外 Bioconductor 软件包</summary>

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("edgeR", "statmod", "ChIPseeker",
                       "TxDb.Hsapiens.UCSC.hg38.knownGene", "org.Hs.eg.db"),
                     ask = FALSE, update = FALSE)
```

</details>

在仓库根目录运行以下命令，输入与样本组成图相同的矩阵和聚类标签。

```bash
Rscript --vanilla example/cancer/differ_peaks.R \
  data/cancer/atac_filter.RDS \
  data/cancer/cluster.csv \
  results_cancer
```

脚本在 `results_cancer/` 中生成三张 PDF 和两份以峰坐标为行名的 RDS 结果表。后续分析也可直接使用下表中的文件。

| 富集方向 | 筛选条件 | 峰数量 | 结果文件 |
|---|---|---:|---|
| 原发组富集 | FDR < 0.05 且 log2 倍数变化 < −1 | 243 | [cluster5_primary_peaks.RDS](data/cancer/cluster5_primary_peaks.RDS) |
| 复发组富集 | FDR < 0.05 且 log2 倍数变化 > 1 | 155 | [cluster5_recurrent_peaks.RDS](data/cancer/cluster5_recurrent_peaks.RDS) |

[第 5 簇差异可及性火山图（PDF）](example/cancer/cluster5_volcano.pdf)中，蓝色表示原发组富集峰，红色表示复发组富集峰。

<a href="example/cancer/cluster5_volcano.pdf"><img src="example/cancer/cluster5_volcano.png" alt="第 5 簇染色质差异可及性火山图" width="720"></a>

| [基因组功能区域分布](example/cancer/ChIPseeker_Annotation_Results1.pdf) | [峰与转录起始位点的距离分布](example/cancer/ChIPseeker_Annotation_Results2.pdf) |
|:---:|:---:|
| [![两组富集峰的基因组功能注释](example/cancer/ChIPseeker_Annotation_Results1.png)](example/cancer/ChIPseeker_Annotation_Results1.pdf) | [![两组富集峰在 TSS 上下游的距离分布](example/cancer/ChIPseeker_Annotation_Results2.png)](example/cancer/ChIPseeker_Annotation_Results2.pdf) |

<a name="cancer-peak-tf"></a>

### 第 5 簇差异峰关联的转录因子（图 4g）

[primary_recurrent_peak_TF.R](example/cancer/primary_recurrent_peak_TF.R) 使用上一步得到的原发组和复发组差异峰，以及对乳腺癌数据执行前述[预处理流程](#preprocessing)时得到的两份文件。[peak_motif_have.RDS](data/cancer/peak_motif_have.RDS) 记录 FIMO 在各个峰中检出的 motif。[motif_TF_predict.RDS](data/cancer/motif_TF_predict.RDS) 根据 Tomtom 与 JASPAR 的比对结果，记录每个 motif 对应的候选转录因子（TF）。

在仓库根目录运行以下命令，直接读取已提供的两组差异峰。绘制柱状图需要 `ggplot2` 和 `scales`。

```bash
Rscript --vanilla example/cancer/primary_recurrent_peak_TF.R \
  data/cancer/cluster5_primary_peaks.RDS \
  data/cancer/cluster5_recurrent_peaks.RDS \
  data/cancer/motif_TF_predict.RDS \
  data/cancer/peak_motif_have.RDS \
  results_cancer
```

脚本在 `results_cancer/` 下生成 [`recurrent_top20_tf.RDS`](data/cancer/recurrent_top20_tf.RDS)，按比例（`Percentage`）从高到低列出**与复发组差异峰关联的前 20 个 TF**。在示例数据中，复发组有 154 个差异峰匹配到 motif，`Percentage` 为计数（`Count`）除以 154。例如，FOXN3 的计数为 133，占 86.4%。

脚本还保存两组峰与 TF 的对应关系（`peak_TF_primary.RDS` 和 `peak_TF_recurrent.RDS`）及各组的柱状图。如果输出目录中有 `peak_anno_primary.RDS` 或 `peak_anno_recurrent.RDS`，脚本也会保存对应组的峰与 TF 注释表。

我们根据下方两份前 20 个 TF 的名单，在 Cytoscape 中手动绘制了图 4g 的两张网络图。将 TSV 文件作为网络导入 Cytoscape 时，选择 `Source` 和 `Target` 作为起点和终点列。

| 原发组富集峰 · `primary_top20_TF.tsv` | 复发组富集峰 · `recurrent_top20_TF.tsv` |
|:---:|:---:|
| ![原发组差异峰关联的 TF](example/cancer/different_peaks_TF_primary.png) | ![复发组差异峰关联的 TF](example/cancer/different_peaks_TF_recurrent.png) |

#### 峰间互作结果

提供原发组和复发组的预测网络后，`primary_recurrent_peak_TF.R` 还会在 `results_cancer/` 下生成两份**峰间互作表**。两份结果均可直接下载。

| 组别 | 输入的预测网络 | 脚本输出文件 |
|---|---|---|
| 原发组 | `cluster_PT.RDS` | [primary_diff_peaks_interaction.RDS](data/cancer/primary_diff_peaks_interaction.RDS) |
| 复发组 | `cluster_RT.RDS` | [recurrent_diff_peaks_interaction.RDS](data/cancer/recurrent_diff_peaks_interaction.RDS) |

脚本保留 `Interaction > 0.2` 的峰对，并要求至少一端属于该组中匹配到 motif 的差异峰。

<details>
<summary>使用原始预测网络重新生成两份 RDS 结果</summary>

仓库未包含这两份原始预测网络。将它们放在仓库根目录后，运行以下命令。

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

### 复发组互作峰关联的基因

[recurrent_genes.R](example/cancer/recurrent_genes.R) 读取上一步 [primary_recurrent_peak_TF.R](example/cancer/primary_recurrent_peak_TF.R) 生成的两份**输入文件**。脚本用 [recurrent_diff_peaks_interaction.RDS](data/cancer/recurrent_diff_peaks_interaction.RDS) 确定互作峰关联的基因，用 [recurrent_top20_tf.RDS](data/cancer/recurrent_top20_tf.RDS) 为匹配到的 TF 设置词云权重。

脚本筛选 `Interaction > 0.5` 的峰对，合并 `Peak1` 和 `Peak2` 两列并去重，再用 ChIPseeker 基于 hg38 进行基因注释，将转录起始位点上下游各 3 kb 设为启动子区域。本步骤使用 `stringr` 以及[差异峰分析](#cancer-differential-peaks)所需的 Bioconductor 包。

在仓库根目录运行以下命令，读取仓库提供的互作表和 TF 表。绘制词云需要 R 包 `wordcloud` 和 `RColorBrewer`。

```bash
Rscript --vanilla example/cancer/recurrent_genes.R \
  data/cancer/recurrent_diff_peaks_interaction.RDS \
  data/cancer/recurrent_top20_tf.RDS \
  results_cancer/recurrent_genes.csv
```

前两个参数指定 RDS 输入文件。若已在[上一步](#cancer-peak-tf)生成其中任一文件，可将对应路径改为 `results_cancer/` 下的同名文件。第三个参数指定 **CSV 输出文件** `results_cancer/recurrent_genes.csv`，每行一个基因符号，无行名和列名。

使用仓库提供的互作表时，筛选后保留 934 行互作记录，去重后得到 551 个峰，对应 213 个不同的基因符号。脚本也将基因符号作为字符向量保存至 `results_cancer/recurrent_genes.RDS`。

#### 复发组互作峰关联基因的词云图

匹配到的基因使用 TF 表中的 `Count` 作为词云权重。示例数据中只有 FOXA1 匹配，权重为 125。其余基因的显示权重从 20 到 50 之间随机抽取整数。每次运行的随机权重和词云布局可能不同。

脚本将权重保存到 `recurrent_genes_df.RDS` 和 `recurrent_genes_df.csv`，并在 `results_cancer/recurrent_genes_wordcloud.pdf` 中绘制最多 200 个词。绘图函数会跳过页面上放不下的词。

<a href="example/cancer/recurrent_genes_wordcloud.pdf"><img src="example/cancer/recurrent_genes_wordcloud.png" alt="复发组互作峰关联基因的词云图，FOXA1 位于中央" width="720"></a>

#### 使用 GEPIA2 进行总体生存分析

1. 打开 [GEPIA2 生存分析页面](http://gepia2.cancer-pku.cn/#survival)，选择 **Survival Plots**。
2. 将 `recurrent_genes.csv` 中的基因符号粘贴到基因签名输入框中。运行分析前，**删除 GEPIA2 无法识别的转录因子（TF）符号**。
3. 选择 **Overall Survival**，指定乳腺癌队列或亚型，设置高、低表达组的划分阈值，生成并下载 Kaplan–Meier 生存曲线。

CSV 文件提供基因符号。要复现原生存曲线，还需使用与原分析一致的 [GEPIA2 基因签名](https://doi.org/10.1093/nar/gkz430)、患者队列和分组阈值。

<a name="pbmc-10k"></a>

## 示例四 · 图 5 中的 PBMC 10K 分析

### 细胞聚类 UMAP 图

在 `pctsnet` 环境中，从仓库根目录运行 [umap.R](example/pbmc_10k/umap.R)。Seurat 使用细胞嵌入的全部 64 个维度计算 UMAP，随机种子设为 `123`。颜色和数字表示 `clusters.csv` 中已有的细胞簇标签。

```bash
Rscript --vanilla example/pbmc_10k/umap.R \
  data/pbmc_10k/rna_filter.RDS \
  data/pbmc_10k/embedding.csv \
  data/pbmc_10k/clusters.csv \
  results_pbmc_10k/pbmc_10k_signac_umap_01.pdf
```

UMAP 使用的 `embedding.csv` 和 `clusters.csv` 均不含细胞 ID，行顺序须与 `rna_filter.RDS` 的列顺序一致。`embedding.csv` 无表头，`clusters.csv` 只有一列，列名为 `x`。

[图 5 的 UMAP 原图（PDF）](example/pbmc_10k/pbmc_10k_signac_umap_01.pdf) · 在其他环境重新计算 UMAP 时，细胞坐标可能有所变化，聚类标签始终取自输入文件。

<a href="example/pbmc_10k/pbmc_10k_signac_umap_01.pdf"><img src="example/pbmc_10k/pbmc_10k_signac_umap_01.png" alt="PBMC 10K 的 UMAP 图，显示 0 至 7 号细胞簇" width="480"></a>

<a name="pbmc-dotplot"></a>

### 各细胞簇的标记基因表达点图（DotPlot）

运行 [dotplot.R](example/pbmc_10k/dotplot.R)，复用绘制 UMAP 时的 RNA 计数矩阵和聚类标签。脚本按矩阵的列顺序读取标签，使用归一化后的 RNA 表达量绘图。

```bash
Rscript --vanilla example/pbmc_10k/dotplot.R \
  data/pbmc_10k/rna_filter.RDS \
  data/pbmc_10k/clusters.csv \
  results_pbmc_10k/dotplot_markers_signac.pdf --figure5
```

`--figure5` 选择原图中展示的 10 个标记基因，其中 `FCGR3A` 显示为 `CD16`。省略该参数时，脚本会将 `ZNF683` 和 `FCER1A` 也纳入计算。

点的大小表示簇内表达该基因的细胞比例，颜色表示平均归一化表达量取对数后的值。脚本仅显示 `log1p(平均归一化表达量) ≥ 0.42` 的点，因此空白处也可能表示表达量低于显示阈值。

[图 5 的标记基因表达点图原件（PDF）](example/pbmc_10k/dotplot_markers_signac.pdf)

<a href="example/pbmc_10k/dotplot_markers_signac.pdf"><img src="example/pbmc_10k/dotplot_markers_signac.png" alt="PBMC 10K 的 0 至 7 号细胞簇中 10 个标记基因的表达情况" width="760"></a>

<a name="pbmc-heatmap"></a>

### 第 0、3、5 簇的差异表达热图

[查看 R 脚本](example/pbmc_10k/differential_expression.R) · [查看原始热图（PDF）](example/pbmc_10k/differential_expression.pdf)

<a href="example/pbmc_10k/differential_expression.pdf"><img src="example/pbmc_10k/differential_expression.png" alt="PBMC 第 0、3、5 簇的 30 个标记基因表达热图" width="900"></a>

每列代表一个细胞。`FindAllMarkers()` 将每个簇与另外两个簇进行比较。脚本按 Seurat 返回的顺序，从每个簇中选取前 10 个满足 `avg_log2FC > 1` 的正向标记基因绘制热图。

**差异表达热图和轨迹图均使用 [cluster.RDS](data/pbmc_10k/cluster.RDS) 中的分组。** 上方 UMAP 和点图使用的 `clusters.csv` 对应另一套分组。运行差异表达脚本前，先按照 RNA 矩阵的列顺序将热图分组导出为 CSV。

```bash
Rscript --vanilla -e 'write.csv(data.frame(x = readRDS("data/pbmc_10k/cluster.RDS")$V1), "pbmc_heatmap_labels.csv", row.names = FALSE)'
Rscript --vanilla example/pbmc_10k/differential_expression.R \
  data/pbmc_10k/rna_filter.RDS \
  pbmc_heatmap_labels.csv \
  results_pbmc_10k/differential_expression.pdf
```

<a name="pbmc-go"></a>

### 第 0、3、5 簇的 GO 生物过程富集分析

[查看 R 脚本](example/pbmc_10k/GO_enrichment.R) · [下载标记基因表](data/pbmc_10k/markers.RDS) · [查看原始热图（PDF）](example/pbmc_10k/GO_enrichment.pdf)

<a href="example/pbmc_10k/GO_enrichment.pdf"><img src="example/pbmc_10k/GO_enrichment.png" alt="PBMC 的 GO 生物过程富集热图，从左到右依次为第 3、5、0 簇" width="800"></a>

直接使用仓库中的 `markers.RDS` 即可运行本示例，无需重新进行差异表达分析。脚本使用各簇的全部正向标记基因，依赖 `clusterProfiler`、`org.Hs.eg.db`、`pheatmap`、`dplyr`、`tidyr` 和 `ggplot2`。

```bash
Rscript --vanilla example/pbmc_10k/GO_enrichment.R \
  data/pbmc_10k/markers.RDS \
  results_pbmc_10k/GO_enrichment.pdf
```

每个簇按校正后 P 值从小到大选取前 20 个 GO 生物过程条目，再取并集绘制热图。颜色表示按行标准化的 `−log10(校正后 P 值)`，红色表示该条目在当前簇中的得分相对较高。注释数据库的版本可能影响结果。

<a name="pbmc-trajectory"></a>

### 第 0、3、5 簇的细胞轨迹与拟时序

[trajectory_GeneSwitches.R](example/pbmc_10k/trajectory_GeneSwitches.R) · [聚类标签](data/pbmc_10k/cluster.RDS) · [细胞坐标](data/pbmc_10k/fa_coordinates.csv)

| [细胞轨迹图（PDF）](example/pbmc_10k/clusters_trajectory.pdf) | [拟时序图（PDF）](example/pbmc_10k/clusters_pseudotime.pdf) |
|---|---|
| [![按细胞簇着色的细胞及 Slingshot 拟合轨迹](example/pbmc_10k/clusters_trajectory.png)](example/pbmc_10k/clusters_trajectory.pdf) | [![按拟时序从深紫色到黄色着色的细胞](example/pbmc_10k/clusters_pseudotime.png)](example/pbmc_10k/clusters_pseudotime.pdf) |

Slingshot 以第 3 簇为起点，使用提供的细胞坐标拟合图中的黑色曲线。左图中，青绿色、紫色和珊瑚红色分别表示第 3、5、0 簇。右图中，颜色从深紫色到黄色表示拟时序从早到晚。

在仓库根目录运行一次以下命令，即可生成这两张图和下方的[四张基因表达及 GeneSwitches 图](#pbmc-geneswitches)。脚本需要 `Matrix`、`Seurat`、`viridisLite`、`fields`、`slingshot`、`SingleCellExperiment` 和 [GeneSwitches](https://github.com/SGDDNB/GeneSwitches)。

```bash
Rscript --vanilla example/pbmc_10k/trajectory_GeneSwitches.R \
  data/pbmc_10k/rna_filter.RDS \
  data/pbmc_10k/cluster.RDS \
  data/pbmc_10k/fa_coordinates.csv \
  results_pbmc_10k/trajectory
```

请保持原始行顺序。`cluster.RDS` 中的 `V1` 列与 RNA 矩阵的列一一对应。`fa_coordinates.csv` 中的 `x,y` 坐标按筛选出第 0、3、5 簇后的细胞顺序排列。两个文件均不含细胞 ID。

<a name="pbmc-geneswitches"></a>

### LEF1 和 RORA 沿细胞轨迹的表达及基因开关分析

[轨迹分析脚本](example/pbmc_10k/trajectory_GeneSwitches.R)在相同的细胞坐标和拟合曲线上展示归一化后的 RNA 表达量。两张图分别使用各自的颜色范围。下方展示原始 PDF，重新运行脚本时会在表达图中添加图例。

| [LEF1 表达图（PDF）](example/pbmc_10k/expressiom_LEF1.pdf) | [RORA 表达图（PDF）](example/pbmc_10k/expressiom_RORA.pdf) |
|---|---|
| [![LEF1 沿细胞轨迹的表达](example/pbmc_10k/expressiom_LEF1.png)](example/pbmc_10k/expressiom_LEF1.pdf) | [![RORA 沿细胞轨迹的表达](example/pbmc_10k/expressiom_RORA.png)](example/pbmc_10k/expressiom_RORA.pdf) |

GeneSwitches 使用同一次 Slingshot 拟合得到的拟时间，分别分析两段轨迹。每个点代表一个基因，横坐标表示估计的开关时间。水平线上方表示基因开启，下方表示基因关闭。点到水平线的距离表示模型拟合优度（伪 R²）。

| [第 3 簇 → 第 5 簇（PDF）](example/pbmc_10k/GeneSwitches_3_5_LEF1_RORA.pdf) | [第 5 簇 → 第 0 簇（PDF）](example/pbmc_10k/GeneSwitches_5_0_LEF1_RORA.pdf) |
|---|---|
| [![第 3、5 簇的基因开关时间轴](example/pbmc_10k/GeneSwitches_3_5_LEF1_RORA.png)](example/pbmc_10k/GeneSwitches_3_5_LEF1_RORA.pdf) | [![第 5、0 簇的基因开关时间轴](example/pbmc_10k/GeneSwitches_5_0_LEF1_RORA.png)](example/pbmc_10k/GeneSwitches_5_0_LEF1_RORA.pdf) |

每段轨迹从表面蛋白编码基因和转录因子中合计选取最多 30 个基因，再从全部基因排名前 30 的结果中补入未重复的基因。不同运行之间，随机下采样结果和标签位置可能有所变化。

<a name="pbmc-scenic"></a>

### 为 SCENIC 准备生成 loom 文件所需的数据

[filter_barcode.R](example/pbmc_10k/SCENIC/filter_barcode.R) 使用轨迹分析中的 [RNA 计数矩阵](data/pbmc_10k/rna_filter.RDS)和[聚类标签](data/pbmc_10k/cluster.RDS)筛选第 0、3、5 簇的细胞。聚类标签的顺序须与 RNA 矩阵的列顺序一致。安装 R 包 `Matrix` 后，在仓库根目录运行以下命令。

```bash
Rscript --vanilla example/pbmc_10k/SCENIC/filter_barcode.R \
  data/pbmc_10k/rna_filter.RDS \
  data/pbmc_10k/cluster.RDS \
  results_pbmc_10k/SCENIC
```

脚本在 `results_pbmc_10k/SCENIC/` 下生成四个文件，供下一步创建 loom 文件使用。

| 输出文件 | 内容 | 对应的 loom 字段 |
|---|---|---|
| `sub_rna.mtx` | Matrix Market 格式的稀疏 RNA 计数矩阵，行为基因，列为细胞 | `/matrix` |
| `sub_genes.tsv` | 每行一个基因名称，与矩阵的行一一对应 | `/row_attrs/Gene` |
| `sub_barcodes.tsv` | 每行一个细胞条形码，与矩阵的列一一对应 | `/col_attrs/CellID` |
| `sub_cluster.csv` | 每行一个细胞的簇编号，与条形码顺序一致 | `/col_attrs/cluster` |

生成 loom 文件时，三个注释文件均按无表头的单列文件读取，保留原始顺序。表达矩阵无需转置。

### 生成 PBMC 10K 的 loom 文件

[create_loom.py](example/pbmc_10k/SCENIC/create_loom.py) 读取上一步生成的四个文件，将 RNA 计数矩阵、基因名称、细胞条形码和簇编号写入同一个 loom 文件。

```bash
python -m pip install loompy==3.0.8
python example/pbmc_10k/SCENIC/create_loom.py \
  results_pbmc_10k/SCENIC/sub_rna.mtx \
  results_pbmc_10k/SCENIC/sub_genes.tsv \
  results_pbmc_10k/SCENIC/sub_barcodes.tsv \
  results_pbmc_10k/SCENIC/sub_cluster.csv
```

输出文件为 `results_pbmc_10k/SCENIC/pbmc_10k.loom`，仅包含第 0、3、5 簇的细胞。

### 运行 SCENIC 并计算调控子活性

[SCENIC_pbmc.R](example/pbmc_10k/SCENIC/SCENIC_pbmc.R) 使用 GENIE3 推断共表达网络，构建共表达模块，根据基序富集结果识别调控子，再使用 AUCell 计算各细胞的调控子活性。请在 Linux 的 R 环境中安装 [SCENIC](https://github.com/aertslab/SCENIC)、AUCell、GENIE3、RcisTarget、SCopeLoomR、doParallel、doRNG 和 Rtsne。本分析使用 RcisTarget 中的人类 v9 基序注释。

从[人类 hg19 cisTarget 数据库归档](https://resources.aertslab.org/cistarget/databases/old/homo_sapiens/hg19/refseq_r45/mc9nr/gene_based/)下载以下两个排名文件，放入 `cisTarget_databases/human/`。SCENIC 初始化时加载两个数据库，推断调控子时使用 10 kb 数据库。

- `hg19-500bp-upstream-7species.mc9nr.feather`
- `hg19-tss-centered-10kb-7species.mc9nr.feather`

原始 SCENIC 分析将筛选后的文件命名为 `sub_pbmc_10k.loom`。在仓库根目录运行以下命令，将上一步的文件复制为该名称并开始分析。

```bash
work=results_pbmc_10k/SCENIC
cp "$work/pbmc_10k.loom" "$work/sub_pbmc_10k.loom"
Rscript --vanilla example/pbmc_10k/SCENIC/SCENIC_pbmc.R \
  "$work/sub_pbmc_10k.loom" cisTarget_databases/human "$work/SCENIC5" 8
```

在 Slurm 集群上，可将上面的 `Rscript` 命令换成以下[任务提交脚本](example/pbmc_10k/SCENIC/SCENIC_pbmc.sh)。

```bash
sbatch example/pbmc_10k/SCENIC/SCENIC_pbmc.sh \
  "$work/sub_pbmc_10k.loom" cisTarget_databases/human "$work/SCENIC5"
```

请同时保留 `SCENIC5/scenicOptions_step4_AUCell_score.rds` 和同目录的 `int/` 文件夹。选项文件记录了活性矩阵的路径，连续型调控子活性得分存放在 `SCENIC5/int/3.4_regulonAUC.Rds` 中。

<a name="pbmc-rss"></a>

### 第 3、5、0 簇的调控子特异性

[analysis.R](example/pbmc_10k/SCENIC/analysis.R) 按细胞条形码将 AUCell 活性得分与 loom 文件中的簇标签对应起来，计算各调控子在每个簇中的特异性得分（RSS）。绘图时排除名称含 `extended` 的调控子。在装有 `ggplot2` 和 `hdf5r` 的 SCENIC 环境中运行以下命令。

```bash
work=results_pbmc_10k/SCENIC
Rscript --vanilla example/pbmc_10k/SCENIC/analysis.R \
  "$work/SCENIC5/scenicOptions_step4_AUCell_score.rds" \
  "$work/sub_pbmc_10k.loom" "$work/rssPlot_regulon.pdf"
```

脚本生成 `results_pbmc_10k/SCENIC/rssPlot_regulon.pdf`。[原图（PDF）](example/pbmc_10k/SCENIC/rssPlot_regulon.pdf)中，点越大、颜色越暖，表示该调控子在对应簇中的特异性越高。

<a href="example/pbmc_10k/SCENIC/rssPlot_regulon.pdf"><img src="example/pbmc_10k/SCENIC/rssPlot_regulon.png" alt="PBMC 第 3、5、0 簇的调控子特异性得分" width="580"></a>

<a name="pbmc-celloracle"></a>

### 使用 CellOracle 模拟敲除 LEF1 和 RORA

[pbmc_LEF1_RORA.ipynb](example/pbmc_10k/celloracle/pbmc_LEF1_RORA.ipynb) 分别为第 0、3、5 簇构建基因调控网络，单独模拟敲除 LEF1 和 RORA，并在同一组 ForceAtlas2 坐标上用箭头展示预测的细胞状态变化。

这一步使用[筛选细胞条形码](#pbmc-scenic)时生成的四个文件和轨迹分析中的坐标文件。请保持细胞顺序不变。四个文件生成后即可运行此示例，无需等待 SCENIC 分析完成。

| 输入目录 | 文件 |
|---|---|
| `results_pbmc_10k/SCENIC/` | `sub_rna.mtx`、`sub_genes.tsv`、`sub_barcodes.tsv`、`sub_cluster.csv` |
| `data/pbmc_10k/` | [fa_coordinates.csv](data/pbmc_10k/fa_coordinates.csv) |

在安装了 CellOracle 和 Scanpy 的 Jupyter 环境中，从仓库根目录打开 notebook，依次运行全部单元格。原分析使用 Python 3.9.22 和 CellOracle 0.20.0。首次运行时，CellOracle 可能需要联网下载人类启动子调控网络。

```bash
jupyter lab example/pbmc_10k/celloracle/pbmc_LEF1_RORA.ipynb
```

两张 PDF 保存到 `results_pbmc_10k/celloracle/`。点击下方预览可查看原始 PDF。

| [模拟敲除 LEF1](example/pbmc_10k/celloracle/quiver_LEF1_KO.pdf) | [模拟敲除 RORA](example/pbmc_10k/celloracle/quiver_RORA_KO.pdf) |
|:---:|:---:|
| [![模拟敲除 LEF1 后预测的细胞状态变化](example/pbmc_10k/celloracle/quiver_LEF1_KO.png)](example/pbmc_10k/celloracle/quiver_LEF1_KO.pdf) | [![模拟敲除 RORA 后预测的细胞状态变化](example/pbmc_10k/celloracle/quiver_RORA_KO.png)](example/pbmc_10k/celloracle/quiver_RORA_KO.pdf) |

两张原始 PDF 的图例与箭头配色不一致。箭头中，珊瑚红、绿色和蓝色分别代表第 0、3、5 簇。仓库中的 notebook 已将图例配色调整为与箭头一致。
