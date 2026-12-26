# PctsNet 第一步预处理

当前 `main` 分支只包含预处理包。程序生成供后续模型使用的 `count_matrix_filter2.csv` 和 `peak_embedding.csv`。提供细胞元数据时还会生成 `metadata_filter.tsv`。原始输入保持不变。每次运行请使用新的输出目录。

细胞聚类、peak 互作预测及原始工作流程见[旧版完整代码（e897e31）](https://github.com/qqwu93/PctsNet/tree/e897e3145dbedd50935ede80df8646fc6ee289ac)。

## 快速验证

公开仓库提供合成示例和[预期输出](example/reference/)。在 Linux 上运行以下命令即可验证安装和 16 维训练，无需下载研究数据。已有仓库时，从根目录执行第三行及其后的命令即可。

```bash
git clone https://github.com/qqwu93/PctsNet.git
cd PctsNet
conda env create -n pctsnet-step1 -f environment.yml
conda activate pctsnet-step1
python -m pip install --no-build-isolation .
bash example/run_demo.sh fixed
bash example/run_demo.sh trained
```

两个示例都应显示 `PASS`，并输出 3 个 peak、3 个细胞和一个 3 × 16 的 peak 嵌入矩阵。安装 MEME Suite 后，可运行 `bash example/run_demo.sh fresh` 验证新的 FIMO 扫描。仅需合成示例时，到这里即可。

## 单独训练 16 维 TF 向量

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
tar -xzf PctsNet_step1_cell_line.tar.gz
cd PctsNet_step1_cell_line
sha256sum -c inputs.sha256
conda env create -n pctsnet-step1 -f environment.yml
conda activate pctsnet-step1
python -m pip install --no-build-isolation .
bash example/run_demo.sh fixed
bash example/run_demo.sh fresh
```

第一个小例子检查输入、过滤、名称映射、去重和向量加和，使用预制的合成命中及向量。第二个例子实际调用 FIMO 并训练 Node2Vec。看到 PASS 后，在同一个目录运行下面的正式任务。已经建好环境时直接激活即可。每次只选需要的模式。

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
```

若要从原来的 69 个 HOMER Motif 重新扫描并训练，执行以下命令。

```bash
bash run_cell_line.sh inputs results_homer homer
```

这一步使用 CPU。默认 seed 为 4500，workers 为 1。如需使用其他种子，可以在命令末尾加 `--seed 42` 并更换输出目录。历史 Node2Vec 脚本使用四个进程且没有指定种子，因此不能要求重新训练后与历史向量逐值相同。可以用 replay 模式核对原结果。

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
