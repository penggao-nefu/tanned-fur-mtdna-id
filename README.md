# 深度鞣制毛干纯线粒体物种鉴定与污染矫正核心分析脚本
# Core Reproducible Scripts for Pure-mtDNA Species Identification of Deeply Tanned Hair Shafts

本代码包与论文《材料与方法》第 2.3.1–2.3.4 节严格对应，包含开源流程运行命令及两项无现成软件替代的核心自编 Python 分析脚本。

## 1. 依赖软件与实测版本
- `fastp` v1.3.6
- `BWA` v0.7.19-r1273 (`aln`/`samse`)
- `SAMtools` v1.23 (`sort`/`depth`/`view`)
- `mapDamage` v2.2.3
- `MEGAHIT` v1.2.9
- `NCBI BLAST+` v2.17.0+ (`makeblastdb`/`blastn`/`blastn-short`)
- `Python` v3.11 + `SciPy` v1.15 (`scipy.stats.poisson.sf`)

## 2. 脚本清单
| 文件名 | 对应论文章节 | 功能说明 |
| :--- | :--- | :--- |
| `00_run_full_pipeline.sh` | 2.3.1–2.3.4 | 全流程命令行串联模板 |
| `01_contamination_tracing.py` | 2.3.2 | 全线粒体核心区高置信变异位点（距两端 >= 5 bp, Phred Q >= 30）主导碱基逐位比对与同批污染溯源 |
| `02_five_criteria_poisson.py` | 2.3.3–2.3.4 | 五项递进式短读段筛选判据（含 250 bp 非重叠窗口空间离散度核验）与 `scipy.stats.poisson.sf` 单侧泊松检验 |
