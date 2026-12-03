# P47 — GENEWIZ 初步分析：做了什么、生成了什么文件、能回答什么问题

日期：2026-12-02　｜　作者：Claude Code　｜　性质：内部文档，非客户交付
物种/细胞：Human（*Homo sapiens*）HEK293T 细胞系　｜　平台：10x Flex（Fixed RNA Profiling），8 样本 / 2 个 GEX pool
交付目录（下称 `ANA/`）：`/srv/external_data/gao_projects/47_Liu_Yuan_scRNA_raw/genewiz_30-1371703644_1124/30-1371703644/01_analysis/`
本文所有清点与数值均为 2026-12-02 在该目录实测。

## 0. 结论（先读这三条）

1. **GENEWIZ 做的是 Cell Ranger 8.0.0 `multi` 的标准默认运行，没有任何定制分析。** 内容包括：按 probe barcode 把 2 个 pool 拆成 8 个样本、把 reads 比对到探针库并计数、cell calling、出 QC 指标，然后**每个样本单独**做 PCA / t-SNE / UMAP、聚类和“簇对样本内其余细胞”的差异表达。**没有跨样本整合（无 `aggr`），没有任何 edited vs control 的比较，也没有 BAM。**
2. **它能回答“数据质量如何、每个样本有多少细胞、样本内部有没有表达异质性”**；10 份网页报告的 alerts 字段全为空（Cell Ranger 未给出告警）。**它回答不了客户的核心问题“编辑效应能否检出”**：既没有组间比较，Flex 数据本身也读不到转录本碱基。
3. **我方用的是它的矩阵和 QC 指标，不用它的聚类和 DE 结论。** 每个样本的簇编号互不对应（10–16 个簇不等）；DE 是细胞级 p 值，且只在单个样本内部比较，不能当作样本级推断。

## 1. GENEWIZ 做了什么

依据 `ANA/<pool>/config.csv`（两份内容结构相同）：

| 步骤 | 实际做法 | 依据 |
| :--- | :--- | :---: |
| 软件 | Cell Ranger 8.0.0 `multi` | config 中 probe-set 路径含 `cellranger-8.0.0` |
| 参考 | `refdata-gex-GRCh38-2020-A` | config `reference` |
| 探针面板 | `Chromium_Human_Transcriptome_Probe_Set_v1.0.1_GRCh38-2020-A.csv` | config `probe-set` |
| 文库 | 每个 pool 一个 Gene Expression 文库（`GEX_1`） | config `[libraries]` |
| 拆样 | pool 1：A-A10…A-D10 → N1-ABE、N2-ABE、N1-CBE、N2-CBE；pool 2：A-E10…A-H10 → N1-Control、N2-Control、CBE-Control、ABE-Control | config `[samples]` |
| BAM | config 写了 `create-bam,true`，但**交付的 364 个文件中没有 BAM** | 实测 |
| 二次分析 | Cell Ranger 默认：每个样本单独做 PCA（10 个主成分）、graph-based 聚类与 k-means（k=2–10）、t-SNE、UMAP、每个簇对样本内其余细胞的 DE | `per_sample_outs/*/analysis/` |
| 定制分析 | **无** | 目录中只有 Cell Ranger 原生输出 |

GENEWIZ 的邮件只说明项目完成、数据可下载，没有附分析说明或报告（客户材料 `client_materials/1_initial_introduction.txt`）。

## 2. 生成了什么文件

共 **364 个文件，约 115 GB**（pool 1 约 59 GB，pool 2 约 56 GB）。分两层：

### 2.1 文库（pool）层：每个 pool 一套，共 2 套

| 文件 | 内容 | 我方用途 |
| :--- | :--- | :---: |
| `config.csv` | Cell Ranger `multi` 运行配置 | 判定平台与样本-barcode 对应（已用） |
| `qc_report.html` | 文库级 QC 网页报告 | 人工查看 |
| `qc_library_metrics.csv` / `qc_sample_metrics.csv` | 文库级与样本级 QC 指标表 | 已录入样本表与文档 |
| `probe_set.csv` | 探针面板（54,580 条） | 判定 R2 是探针、MT 探针足迹（已用） |
| `filtered_feature_bc_matrix{,.h5}` | 该 pool 全部 4 个样本的细胞合在一起的矩阵（pool 1 为 70,704 个细胞） | 不用，改用逐样本矩阵 |
| `raw_feature_bc_matrix{,.h5}` | 该 pool 全部 barcode（pool 1 为 3,207,689 个） | 不用 |
| `raw_probe_bc_matrix.h5` | 文库级探针 × barcode 矩阵 | 不用 |
| `raw_molecule_info.h5` | 文库级逐分子信息（约 20 GB） | 不用 |
| `raw_cloupe.cloupe` | Loupe Browser 文件 | 给客户自行浏览用 |
| `multiplexing_analysis/cells_per_tag.json` | 每个 probe barcode 的细胞数（384 个位置中 4 个非空） | 核对拆样（已用） |
| `multiplexing_analysis/frp_gem_barcode_overlap.csv` | 同 pool 样本两两 GEM 重叠率 | 证明同 pool 样本共享液滴（已用：11.4–17.4%） |

### 2.2 样本层：`per_sample_outs/<样本>/`，每个样本一套，共 8 套

| 文件 | 内容 | 我方用途 |
| :--- | :--- | :---: |
| `web_summary.html` | 单样本 QC 网页报告 | 人工查看 |
| `metrics_summary.csv` | 单样本 QC 指标（细胞数、median UMI/genes、比对率、gDNA 估计等） | 已录入 |
| `sample_filtered_feature_bc_matrix{,.h5}` | **cell calling 后的单样本表达矩阵** | **round-1 分析起点** |
| `sample_raw_feature_bc_matrix{,.h5}` | 单样本全部 barcode | ambient 估计（decontX） |
| `sample_filtered_barcodes.csv` | 被判为细胞的 barcode 列表 | 核对 |
| `sample_raw_probe_bc_matrix.h5` | 探针级矩阵（54,580 探针 × barcode） | 未用；探针级分析的唯一入口 |
| `sample_molecule_info.h5` | 逐分子信息（约 4 GB/样本） | 未用；可做下采样、饱和度分析 |
| `sample_cloupe.cloupe` | Loupe Browser 文件 | 给客户自行浏览用 |
| `analysis/pca/gene_expression_10_components/` | PCA：投影、载荷、方差解释、所选基因 | 不用 |
| `analysis/tsne/`、`analysis/umap/` | 二维坐标 | 不用 |
| `analysis/clustering/` | graph-based 聚类 + k-means（k=2–10），共 10 套聚类 | 不用 |
| `analysis/diffexp/` | 与上面 10 套聚类一一对应的 DE 表 | 不用 |

## 3. 关键数值

### 3.1 单样本指标（来自 `metrics_summary.csv`）

| 样本 | pool | Cells | Median UMI/cell | Median genes/cell | Reads in cells | graph-based 簇数 |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| N1-ABE | 1 | 15,245 | 47,228 | 8,625 | 1,358,931,130 | 13 |
| N2-ABE | 1 | 19,027 | 52,216 | 8,867 | 1,859,024,169 | 14 |
| N1-CBE | 1 | 20,706 | 48,541 | 8,878 | 1,941,921,733 | 15 |
| N2-CBE | 1 | 15,726 | 58,424 | 9,175 | 1,693,758,770 | 12 |
| N1-Control | 2 | 20,780 | 61,946 | 9,109 | 2,222,181,629 | 15 |
| N2-Control | 2 | 20,053 | 61,535 | 9,199 | 2,192,306,043 | 14 |
| CBE-Control | 2 | 12,480 | 26,250 | 6,840 | 746,751,973 | 16 |
| ABE-Control | 2 | 12,027 | 42,071 | 8,209 | 949,000,266 | 10 |

### 3.2 文库指标（pool 1 / pool 2）

reads 72.7 亿 / 64.8 亿；Sequencing saturation 33.3% / 26.7%；Valid barcodes 96.43% / 96.54%；Valid probe barcodes 97.80% / 97.91%；Q30 RNA read 96.18% / 96.23%。gDNA 来源 UMI 估计两个 pool 均约 0.0088%（可忽略）。

### 3.3 它的 DE 表长什么样

`analysis/diffexp/gene_expression_graphclust/differential_expression.csv`：每行一个基因（N1-Control 为 17,770 行），每个簇三列：`Mean Counts`、`Log2 fold change`、`Adjusted p value`。比较方式是**同一个样本内**“该簇 vs 其余所有细胞”，统计单位是细胞。

## 4. 能回答什么问题

| 问题 | 能否回答 | 依据 / 说明 |
| :--- | :---: | :--- |
| 测序与文库质量是否合格 | ✅ | Q30、valid barcode、比对率均高；网页报告无告警 |
| 8 个样本拆得对不对 | ✅ | config 的 barcode 对应 + `cells_per_tag.json`；我方已从原始 reads 独立互证（约 96% reads 归入 4 个 probe barcode） |
| 每个样本有多少细胞、复杂度如何 | ✅ | `metrics_summary.csv`；中位 6,840–9,199 genes/cell |
| 样本间深度是否均衡 | ✅（需自己算） | 从 `Reads in cells` 算出最大/最小差 2.98×，CBE-Control 最浅；报告本身未提示 |
| 同 pool 样本是否独立 | 部分 | `frp_gem_barcode_overlap.csv` 显示共享 GEM 11.4–17.4%；是否构成问题需我方判断 |
| **单个样本内部**有没有表达异质性 | 探索性 ✅ | 每个样本 10–16 个簇；但 293T 是单一细胞系，这些簇多半反映细胞周期等状态，不是细胞类型 |
| 样本之间的簇能否对应 | ❌ | 每个样本单独聚类，簇编号互不对应；要跨样本比较必须重新整合聚类（我方 round-1 已做） |
| **edited vs control 是否有表达差异** | ❌ | 没有任何跨样本比较；而且组别与 pool 完全共线，即使做了也无法归因 |
| 某个基因在组间是否“显著”变化 | ❌ | 它的 p 值是细胞级、样本内的；我方实测细胞级检验在同条件两个样本之间就能报出 10,850 个“显著”基因 |
| **编辑是否成功 / 编辑率** | ❌ | Flex 读的是探针，不是转录本碱基；没有 BAM，也不会有可用的 BAM |
| 编辑器、gRNA 等外源序列是否表达 | ❌ | 标准探针面板里没有这些序列 |

## 5. 和我方分析的关系

| 环节 | GENEWIZ | 我方 round-1（`output_results/round1_descriptive_1125/`） |
| :--- | :--- | :--- |
| 拆样与计数 | Cell Ranger `multi` | 直接沿用（Flex 没有经过验证的替代流程） |
| cell calling | Cell Ranger 默认 | 沿用 filtered 矩阵，不自己切阈值 |
| QC 过滤 | 无（只做 cell calling） | 逐样本 3×MAD 过滤：136,044 → 113,241 个细胞 |
| doublet / ambient | 无 | scDblFinder 标记；decontX 估计 ρ |
| 跨样本整合 | 无 | Harmony（batch = pool），Leiden 得到 11 个簇 |
| 样本间比较 | 无 | pool 内可识别的对比，只给 log2FC，不给 p 值 |
| DE | 样本内、细胞级、簇对其余细胞 | 不使用其结论 |

**要不要交给客户**：GENEWIZ 的输出客户手里可能已经有一份（邮件发给的是 Hong Yu）。其中 `.cloupe` 与 `web_summary.html` 适合客户自己浏览。我方报告里要说清楚：它的簇与 DE 是逐样本的探索性结果，不能用来回答编辑效应问题。

## 6. 复核方式

```bash
ANA=/srv/external_data/gao_projects/47_Liu_Yuan_scRNA_raw/genewiz_30-1371703644_1124/30-1371703644/01_analysis
find $ANA -type f | wc -l                                   # 364
cat $ANA/*/config.csv                                        # 软件、参考、探针面板、拆样
find $ANA -name '*.bam' -o -name '*.cram' | wc -l            # 0
grep -oE '"alerts":\[[^]]*\]' $ANA/*/per_sample_outs/*/web_summary.html $ANA/*/qc_report.html   # 10 个，全为 []
for s in $ANA/*/per_sample_outs/*; do echo "$(basename $s) $(tail -n +2 $s/analysis/clustering/gene_expression_graphclust/clusters.csv | cut -d, -f2 | sort -u | wc -l)"; done   # 每样本簇数
```

相关文档：[P47_data_quality_steps_rationale_1202_cn.md](P47_data_quality_steps_rationale_1202_cn.md)、[../data_format/P47_10x_Flex_data_format_1125.md](../data_format/P47_10x_Flex_data_format_1125.md)
