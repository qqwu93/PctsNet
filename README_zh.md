# PctsNet 从原始计数矩阵到细胞簇互作网络

[English](README.md) · [合成示例](example/run_pipeline_demo.sh) · [旧版完整脚本](https://github.com/qqwu93/PctsNet/tree/e897e3145dbedd50935ede80df8646fc6ee289ac)

新版依次完成计数过滤、Motif 匹配、16 维 Node2Vec 训练、Signac LSI 降维、细胞聚类、分簇拼接和峰互作预测。每个预测簇单独训练一个模型，簇内所有合格窗口共享参数。输出网络只包含 Pearson 互作得分。

## 安装和验证

下面的命令用于 Linux x86-64 CPU 环境。若使用 GPU，请先安装与服务器 CUDA 环境兼容的 PyTorch，跳过下面安装 CPU 版 torch 的一行。安装包沿用名称 `pctsnet-preprocess`，完整运行需要安装 `[models]`。

```bash
git clone https://github.com/qqwu93/PctsNet.git
cd PctsNet
conda env create -f environment.yml
conda activate pctsnet
python -m pip install --index-url https://download.pytorch.org/whl/cpu torch==2.7.1
python -m pip install --no-build-isolation '.[models]'
bash example/run_pipeline_demo.sh demo
```

示例自动生成 120 个 peak、64 个细胞和模拟的 FIMO 命中记录。为缩短验证时间，仅在该示例中使用 10 个 LSI 分量、最多 160 轮细胞训练和 3 轮峰训练。脚本按预测簇核对子矩阵、拼接维度以及每一对峰的 Pearson 得分。每个簇应有 6,692 个不同峰对，其中 1,540 个峰对出现在两个窗口里。看到 `PASS` 表示接口测试通过。不同运行环境下预测的簇数和具体分值可能不同。合成结果只用于检验程序。[互作表示例](example/reference/pearson_pairs_preview.csv)摘自 0.2.0 版的一次合成数据 CPU 运行，展示第 0 簇中分别来自一个窗口和两个窗口的各三条记录。

如需从 DNA 序列重新运行 FIMO，建议将 MEME Suite 安装到独立环境。使用已有命中结果时可跳过这一步。

```bash
conda create -y -n pctsnet-fimo -c conda-forge -c bioconda python=3.10 meme=5.5.2
export PATH="$PATH:$(conda run -n pctsnet-fimo which fimo | xargs dirname)"
bash example/run_demo.sh fresh
```

## 已有过滤结果时一条命令运行

例如，将以下文件放在同一个目录 `results_train`。所有输入都应来自同一次预处理。

| 文件 | 内容 |
|---|---|
| `count_matrix_filter2.RDS` | 行为 peak，列为细胞，保留原始 ID |
| `peak_embedding.csv` | 第一列为 peak ID，随后为 16 列向量 |
| `metadata_filter.tsv` | 可选。细胞 ID 和 label 仅用于计算 ARI、AMI 和 NMI 等指标 |

```bash
pctsnet-run --data-dir results_train --output-dir run --device auto --seed 4500
```

在服务器后台使用物理 GPU 6 时，可以执行下面的命令。此时进程内的设备编号为 `cuda:0`。输出目录必须是新目录或空目录。

```bash
CUDA_VISIBLE_DEVICES=6 nohup pctsnet-run --data-dir results_train --output-dir run_gpu --device cuda:0 --seed 4500 > pctsnet.log 2>&1 &
tail -f pctsnet.log
```

默认处理所有预测簇。只处理某些簇时可添加 `--cell-types 0 2`。添加 `--no-metadata` 可以跳过已有参考标签。只需合并后的互作表时，加 `--pairs-only` 可省去较大的逐窗口 `results_<id>.pkl`，模型、训练记录和诊断指标仍会保存。

## 分步操作

下列命令与一条命令运行的主要步骤相同，使用另一套输出目录。没有标签时去掉前两行命令中的 `--metadata` 及其路径。

```bash
pctsnet-lsi --counts results_train/count_matrix_filter2.RDS --metadata results_train/metadata_filter.tsv --out stages/lsi
pctsnet-cells --lsi stages/lsi/signac_reductions.csv --metadata stages/lsi/signac_metadata.tsv --out stages/cells
pctsnet-windows --counts stages/lsi/signac_counts.csv --cells-dir stages/cells --peak-embedding results_train/peak_embedding.csv --out stages/windows
pctsnet-peaks --data-dir stages/windows --output-dir stages/networks --cell-types all --device auto
```

- `signac_to_python.R` 从过滤后的矩阵计算 TF-IDF，按 q10 筛选特征并运行 SVD。默认随机种子为 1234，最多取 50 维。导出的计数矩阵与 LSI 使用同一份 RDS。
- `cell_line.py` 使用所有导出的 LSI 分量训练细胞 VGAE，隐藏层和嵌入维度为 128 和 64。对细胞嵌入的非负余弦相似度图运行 Louvain，默认分辨率 2。簇编号只表示本次预测分组，需另行注释生物学细胞类型。
- `contact.py` 按预测簇筛选细胞列。每个 peak 只对计数大于 0 的细胞取嵌入均值，每个细胞只贡献一次。无可及细胞时，标准化前的均值向量为零。分别对这 64 维特征与 16 维 peak 特征按列做 Z-score 标准化，按 peak ID 对齐后得到 80 维特征。
- 按染色体以 peak 起点建 500 kb 的闭区间窗口，步长 250 kb。起点距离的权重为 `max(1, d)^(-0.75)`。默认保存至少 10 个 peak 的窗口，训练时要求至少 31 个。
- `peak_embedding_GCN_per_type.py` 在每个簇内联合训练所有合格窗口，默认种子 4500，批大小 32，最多 5,000 轮。连续 50 轮平均训练损失未改善时提前停止，恢复最佳权重。训练保留图和特征重建，推理只使用峰嵌入的 Pearson 相关系数。同一无向峰对跨窗口取算术平均，去除自环。保留零分和负分，有任意一个窗口相关系数未定义时记为 `NA`。

## 复核聚类结果

从 0.2.1 版起，细胞模型按原脚本的边顺序逐项累加对比损失。该计算耗时较长，结果可能与 0.2.0 版批量求和得到的分簇不同。默认使用 1 个 CPU 线程。Louvain 根据数据划分簇，不预设类别数。跨环境核对结果时，可以比较 cells/cell_metrics.json 内的细胞顺序和 LSI 数值校验值、软件版本、种子、设备、线程数、分辨率及每个簇的细胞数。

## 结果文件

| 目录 | 内容 |
|---|---|
| `lsi/` | `signac_reductions.csv` 和 RDS、`signac_counts.csv`、可选元数据、LSI 版本和参数 |
| `cells/` | `cell_clusters.tsv` 预测簇、`cell_embeddings.csv` 细胞向量、训练历史和指标 |
| `windows/` | 各簇的 `counts_<id>.npz`、`combined_<id>.pkl`、`<id>_windows.pkl` 和 `<id>_distances.pkl` |
| `windows/cluster_summary.tsv` | 每簇细胞数、peak 数、特征维度和窗口数。只有一个细胞的簇会保留并提示，解释网络时应谨慎 |
| `networks/pairs_<id>.csv.gz` | 每个簇的最终网络。列名为 `peak1`、`peak2`、`pearson` 和 `n_windows` |
| `networks/` 其余文件 | 每簇的 config、history、model、metrics 和可选逐窗口 results。metrics 是保留的 KNN 图边内部诊断，不能替代实验参考验证 |
| `pipeline.json` | 一键流程成功结束时生成的运行参数和各簇网络清单 |

用 Python 读取第 0 簇的原始计数子矩阵和互作网络时，行标签取自 `peak_ids.tsv`，列标签取自 `cells_0.tsv`。

```python
from scipy.sparse import load_npz
import pandas as pd

counts = load_npz("run/windows/counts_0.npz")
peaks = pd.read_csv("run/windows/peak_ids.tsv", sep="\t", dtype=str, keep_default_na=False)
cells = pd.read_csv("run/windows/cells_0.tsv", sep="\t", dtype=str, keep_default_na=False)
assert counts.shape == (len(peaks), len(cells))
pairs = pd.read_csv("run/networks/pairs_0.csv.gz")
print(pairs.head())
```

只读取可信来源的 pickle 文件。若已经有某个簇的两个窗口文件，可单独运行 `pctsnet-peaks`，无需重新做 LSI 和细胞聚类。

## 从原始矩阵开始预处理

如需从原始数据运行全部步骤，先按下面的步骤生成 16 维 peak 向量，再将该输出目录传给上面的 `pctsnet-run`。已有过滤结果时可以跳过本节。

### 单独训练 16 维 TF 向量

蛋白互作网络文件统一命名为 `protein_protein.txt`，使用制表符分隔，列名为 `protein1` 和 `protein2`。可以先用[合成示例文件](example/protein_protein.txt)验证接口。

```bash
pctsnet-node2vec --ppi example/protein_protein.txt --out demo_vectors.txt
```

示例输出的首行为 `3 16`，表示 3 个蛋白质，每个向量 16 维。使用自己的数据时，可以在存放 `protein_protein.txt` 的目录直接运行 `pctsnet-node2vec`。仓库根目录下也可运行 `python node2vec.py`。默认输出为 `node2vec_embeddings.txt`。需要重新运行时请用 `--out` 指定新文件名。

## 1. 选择研究数据的运行模式

| 命令最后一个参数 | Motif 来源 | TF 向量 | 用途 |
|---|---|---|---|
| jaspar | 用 FIMO 直接扫描 841 个 JASPAR 2022 Motif | 新训练 | 使用完整的 JASPAR 矩阵集 |
| homer | 用 FIMO 扫描原来的 69 个 HOMER Motif | 新训练 | 重跑原扫描，依赖已筛选的 HOMER 矩阵和 Tomtom 表 |
| train | 读取原来的 fimo_scan/fimo.tsv | 新训练 | 固定 Motif 命中，验证 Node2Vec |
| replay | 读取原来的 fimo_scan/fimo.tsv | 读取历史向量 | 核对论文历史结果 |

原数据的 `motif_TF.txt` 有 841 行，包含 ID 和 TF 名称。FIMO 还需要带碱基概率矩阵的 MEME 文件和 DNA 序列。原来使用 HOMER 的 75 个 Motif 与 JASPAR 做 Tomtom 比较，筛出 69 个进行 FIMO 扫描。直接扫描全部 JASPAR 矩阵后，保留的 peak 和 TF 集合可能改变。两种结果需要独立保存和命名。

## 2. 在 Linux 服务器上运行

研究数据需要单独准备。请将实际的蛋白互作网络放在 `inputs/protein_protein.txt`，其余文件名见 [run_cell_line.sh](run_cell_line.sh)。如果已有包含实际输入的本地压缩包，可将它传到有权访问这些数据的服务器，在压缩包所在目录执行以下命令。该压缩包未包含在公开仓库中。

```bash
tar -xzf PctsNet_pipeline_cell_line.tar.gz
cd PctsNet_pipeline_cell_line
sha256sum -c inputs.sha256
conda activate pctsnet
python -m pip install --no-build-isolation '.[models]'
bash example/run_pipeline_demo.sh
```

请先按上面的安装步骤准备环境。若沿用历史命中，选择 train 模式。若要重新扫描，请先确保 fimo 命令可用。

直接扫描 JASPAR 并训练 Node2Vec，后台提交命令如下。

```bash
nohup bash run_cell_line.sh inputs results_jaspar jaspar > step1_jaspar.log 2>&1 &
tail -f step1_jaspar.log
```

若要验证原论文数据，另选一个输出目录。

```bash
bash run_cell_line.sh inputs results_replay replay
```

若要固定历史 FIMO 命中并重新训练 TF 嵌入，执行以下命令。

```bash
bash run_cell_line.sh inputs results_train train
pctsnet-run --data-dir results_train --output-dir analysis --device auto --seed 4500
```

若要从原来的 69 个 HOMER Motif 重新扫描并训练，执行以下命令。

```bash
bash run_cell_line.sh inputs results_homer homer
```

预处理使用 CPU。默认 seed 为 4500，workers 为 1。如需使用其他种子，可以在命令末尾加 `--seed 42` 并更换输出目录。历史 Node2Vec 脚本使用四个进程且没有指定种子，因此不能要求重新训练后与历史向量逐值相同。可以用 replay 模式核对原结果。

在 `example/run_demo.sh fresh` 或正式 JASPAR 扫描出错时，先看输出目录的 `fimo.log`。若 FIMO 发出命中存储上限警告，请先评估内存，再通过 `--max-stored-scores` 调整并重新运行。请保留完整日志和参数。成功完成的目录会有 `run.json`。

## 3. 换成自己的数据

参考 [英文说明](README.md) 中的通用命令。输入计数矩阵的行为 peak，列为细胞。行名可以是 chr1-10292-10791 或 chr1:10292-10791。细胞标签可选，通过 ID 对齐，不能按行号猜测。默认同时在原始矩阵上计算每个 peak 和细胞的总计数，保留行和 ≥ 10、列和 ≥ 200。阈值可通过 `--min-peak` 和 `--min-cell` 修改。

FIMO 扫描的是每个 peak 对应的 DNA 序列。原数据已有 `peak_seq.txt`，其长度为 end 减 start，默认 `--coordinates bed`。使用其他数据时必须替换成与新 peak 坐标和基因组版本对应的 FASTA。也可使用 `--genome genome.fa` 和同目录的 genome.fa.fai。若原始坐标为 1-based 闭区间，应指定 `--coordinates closed`。不要将原来的 FIMO 结果直接套用到不同的峰集。

## 4. 查看结果

- `peak_TF.tsv.gz` 每行一个保留的 peak。motif_ids 为命中的 Motif，TFs 为全部候选 TF，TFs_in_PPI 为实际参与向量求和的 TF。多个名字用竖线分隔。区分大小写，保留复合名称。
- `node2vec_embeddings.txt` 记录新训练的 16 维蛋白向量。重复和反向边合并。每个 peak 内同一个 TF 只求和一次。没有 Motif 的 peak 被移除，有 Motif 但无 PPI 对应 TF 的 peak 保留全零向量。
- `jaspar`、`homer` 和 `train` 都会训练 16 维向量。只有显式指定 `--tf-vectors` 或使用 `replay` 时才读取已有向量。历史存档为 128 维，重放时保持其原有维度。需要 16 维时请使用新训练结果。
- `count_matrix_filter2.RDS` 和 `peak_embedding.RDS` 的行名与顺序应完全一致。CSV 的第一列是峰名，Python 读取时指定 `index_col=0`。
- `matrix_stats.tsv` 给出各步的数量，`run.json` 记录运行模式、参数、软件版本和文件校验值。

```r
library(Matrix)
d <- "results_jaspar"
counts <- readRDS(file.path(d, "count_matrix_filter2.RDS"))
embedding <- readRDS(file.path(d, "peak_embedding.RDS"))
stopifnot(identical(rownames(counts), rownames(embedding)), ncol(embedding) == 16)
dim(counts)
dim(embedding)
con <- gzfile(file.path(d, "peak_TF.tsv.gz"), "rt")
links <- read.delim(con, nrows = 3, check.names = FALSE)
close(con)
strsplit(links$TFs_in_PPI[1], "|", fixed = TRUE)[[1]]
```

历史命中对应 157,358 个初筛峰、549 个细胞，其中 75 个峰无 Motif，最终为 157,283 个峰，含 21 个无匹配 TF 向量的峰。这里的数目只适用于历史命中。用新的 JASPAR 扫描时应以新的运行记录为准。
