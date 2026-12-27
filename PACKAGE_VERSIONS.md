# PctsNet package versions

[Installation](README.md#install-and-verify) · [中文安装说明](README_zh.md#安装和验证)

These tables describe the published installation configuration for Linux x86-64. They list the direct dependencies of PctsNet and the packages pinned for TF embedding. To capture every transitive dependency on your machine, see [Check installed versions](#check-installed-versions).

## Python

The [main environment](environment.yml) runs PctsNet. The [Node2Vec environment](environment-node2vec.yml) is used only when training TF embeddings. [Node2Vec 0.5.0](https://pypi.org/pypi/node2vec/0.5.0/json) requires NumPy below 2, so the two interpreters use separate NumPy installations.

| Package | Main · `pctsnet` | TF embeddings · `pctsnet-node2vec` |
|---|---|---|
| Python | **3.13.5** | **3.12.13** |
| pctsnet-preprocess | 0.2.1 | — |
| node2vec | — | **0.5.0** |
| numpy | 2.2.6 | 1.26.4 |
| scipy | 1.15.3 | 1.13.1 |
| networkx | 3.4.2 | 3.4.2 |
| gensim | — | 4.3.3 |
| pandas | 2.2.3 | — |
| scikit-learn | 1.6.1 | — |
| python-louvain (`community`) | 0.16 | — |
| torch | 2.7.1 (CPU) | — |
| joblib | 1.6.0 (resolved) | 1.5.1 |
| tqdm | — | 4.67.1 |
| smart-open | — | 7.1.0 |
| wrapt | — | 1.17.2 |
| pip | 25.1.1 | 25.1.1 |
| setuptools | 80.9.0 | — |
| wheel | 0.45.1 | — |

A dash means the package is not explicitly requested in that environment. The CPU installation and Docker image use PyTorch 2.7.1. For CUDA, record the exact build installed on your system. The [package metadata](pyproject.toml) allows compatible PyTorch versions for other installations.

<details>
<summary>Additional Python packages resolved for the Linux CPU installation</summary>

These versions came from a dependency resolution with the PyTorch CPU wheel and PyPI. They may change on a fresh install. The Node2Vec environment pins its dependencies in the table above.

| Main environment package | Resolved version |
|---|---|
| cloudpickle | 3.1.3 |
| filelock | 4.7.0 |
| fsspec | 2026.9.0 |
| Jinja2 | 3.1.6 |
| joblib | 1.6.0 |
| MarkupSafe | 3.0.4 |
| mpmath | 1.3.0 |
| python-dateutil | 4.0.0 |
| pytz | 2026.6 |
| sympy | 1.14.0 |
| threadpoolctl | 3.8.0 |
| typing-extensions | 4.16.0 |
| tzdata | 2026.6 |

</details>

## R

The main environment includes **R 4.4.2**. The GM12878 example uses data.table, dplyr, ggplot2, scales and the Bioconductor packages listed below.

| Package | Version | Used for |
|---|---|---|
| Matrix | 1.7-6 | Sparse count matrices |
| data.table | 1.17.8 | Input, output and tabular operations |
| dplyr | 1.2.1 | PCHi-C coverage by score and distance |
| ggplot2 | 4.0.5 | PCHi-C enrichment and coverage plots |
| scales | 1.4.0 | Percentage labels for PCHi-C coverage |
| SeuratObject | 5.4.0 | Assay objects and embeddings |
| Seurat | 5.5.0 | UMAP visualization of predicted cell clusters |
| uwot | 0.2.4 | UMAP implementation used by Seurat |
| Signac | 1.16.0 | TF-IDF, feature selection and LSI |
| GenomicRanges | 1.58.0 | Genomic overlap queries |
| IRanges | 2.40.0 | Genomic intervals |
| S4Vectors | 0.44.0 | Query and subject indices |

Conda spells the Matrix release `1.7_6`. Base R packages such as `utils` are supplied with R.

<details>
<summary>Additional R and Bioconductor packages resolved for Linux</summary>

These are Conda package names and versions from the Linux x86-64 dependency resolution. They may change on a fresh install. The list excludes operating system libraries.

| Conda package | Resolved version |
|---|---|
| bioconductor-biocgenerics | 0.52.0 |
| bioconductor-biocparallel | 1.40.0 |
| bioconductor-biostrings | 2.74.0 |
| bioconductor-data-packages | 20260207 |
| bioconductor-genomeinfodb | 1.42.0 |
| bioconductor-genomeinfodbdata | 1.2.13 |
| bioconductor-rhtslib | 3.2.0 |
| bioconductor-rsamtools | 2.22.0 |
| bioconductor-ucsc.utils | 1.2.0 |
| bioconductor-xvector | 0.46.0 |
| bioconductor-zlibbioc | 1.52.0 |
| r-askpass | 1.2.1 |
| r-bh | 1.87.0_1 |
| r-bitops | 1.1_0 |
| r-cli | 3.6.6 |
| r-codetools | 0.2_20 |
| r-colorspace | 2.1_3 |
| r-cpp11 | 0.5.5 |
| r-crayon | 1.5.3 |
| r-curl | 8.2.0 |
| r-digest | 0.6.39 |
| r-dotcall64 | 1.2 |
| r-ellipsis | 0.3.3 |
| r-fansi | 1.0.7 |
| r-farver | 2.1.2 |
| r-fastmatch | 1.1_8 |
| r-formatr | 1.14 |
| r-futile.logger | 1.4.9 |
| r-futile.options | 1.0.1 |
| r-future | 1.83.0 |
| r-future.apply | 1.21.0 |
| r-generics | 0.1.4 |
| r-globals | 0.20.0 |
| r-glue | 1.8.1 |
| r-gtable | 0.3.6 |
| r-httr | 1.4.9 |
| r-irlba | 2.4.1 |
| r-isoband | 0.3.0 |
| r-jsonlite | 2.0.0 |
| r-labeling | 0.4.3 |
| r-lambda.r | 1.2.4 |
| r-lattice | 0.23_1 |
| r-lifecycle | 1.0.5 |
| r-listenv | 1.1.0 |
| r-magrittr | 2.0.5 |
| r-mime | 0.13 |
| r-munsell | 0.5.1 |
| r-openssl | 2.6.0 |
| r-parallelly | 1.50.0 |
| r-patchwork | 1.3.2 |
| r-pbapply | 1.7_4 |
| r-pillar | 1.11.1 |
| r-pkgconfig | 2.0.3 |
| r-progressr | 1.1.0 |
| r-purrr | 1.2.2 |
| r-r6 | 2.6.1 |
| r-rcolorbrewer | 1.1_3 |
| r-rcpp | 1.1.2 |
| r-rcpproll | 0.4.0 |
| r-rlang | 1.3.0 |
| r-s7 | 1.0.1 |
| r-snow | 0.4_4 |
| r-sp | 2.2_3 |
| r-spam | 2.11_4 |
| r-stringi | 1.8.7 |
| r-stringr | 1.6.0 |
| r-sys | 3.4.3 |
| r-tibble | 3.3.1 |
| r-tidyr | 1.3.2 |
| r-tidyselect | 1.2.1 |
| r-utf8 | 1.2.6 |
| r-vctrs | 0.7.3 |
| r-viridislite | 0.4.3 |
| r-withr | 3.0.3 |

</details>

## External tools

| Tool | Version | Scope |
|---|---|---|
| MEME Suite (FIMO) | 5.5.2 | Fresh motif scans only, in a separate Python 3.10 environment |
| micromamba | 2.10.0 | [Docker base image](Dockerfile) |

## Check installed versions

Run these commands with the main environment active. The first check reads the Node2Vec interpreter directly and does not train a model.

```bash
pctsnet-node2vec --check
python --version
python -m pip list --format=freeze
"$PCTSNET_NODE2VEC_PYTHON" -m pip list --format=freeze
Rscript --vanilla -e 'print(R.version.string); print(installed.packages()[, c("Package", "Version")])'
```

After preprocessing with newly trained vectors, `run.json` records the main Python version under `versions.python` and the TF embedding environment under `versions.node2vec_environment`. Reusing saved vectors skips the Node2Vec environment.

## Updating an existing installation

To keep an older main environment intact, create a new one from the current repository. If the Node2Vec environment is already configured, skip its creation command.

```bash
conda env create -n pctsnet-313 -f environment.yml
conda env create -f environment-node2vec.yml
conda env config vars set -n pctsnet-313 PCTSNET_NODE2VEC_PYTHON="$(conda run -n pctsnet-node2vec python -c 'import sys; print(sys.executable)')"
conda activate pctsnet-313
python -m pip install --index-url https://download.pytorch.org/whl/cpu torch==2.7.1
python -m pip install --no-build-isolation '.[models]'
python -m pip check
pctsnet-node2vec --check
```
