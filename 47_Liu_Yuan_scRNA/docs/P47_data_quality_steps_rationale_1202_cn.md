# P47 — Liu Yuan 293T 单细胞：数据形式、质量、已完成步骤与 rationale

日期：2026-12-02　｜　作者：Claude Code　｜　物种/细胞：Human（*Homo sapiens*）HEK293T 细胞系　｜　平台：10x Fixed RNA Profiling（Flex），8 样本 / 2 个 GEX pool
性质：**内部说明文档，非客户交付，不对外发送。** 本文是汇总导读；各项细节的权威来源见文末 §7，数字均取自那些文件，本文不另行重算。

## 0. 结论（先读这四条）

1. **数据是 10x Flex 探针式文库，不是常规 3′/5′ 文库。** 测序读到的是 50 nt 合成探针，不是转录本碱基（实测 88.5% 的 R2 前 50 nt 与探针库逐字相同）。⇒ **本批数据在原理上不能判定碱基编辑与否**；这不是深度或 BAM 的问题，补发 BAM 也解决不了。客户“能否检出编辑效应”这个问题，本批数据只能回答“表达层面”，不能回答“碱基层面”。
2. **技术质量好，足以做表达分析。** 公司 cell calling 合计 136,044 个细胞，中位 6,840–9,199 genes/cell；我方逐样本 MAD 质控后保留 **113,241** 个细胞（剔除 16.8%）。需要带着走的三处不均衡：样本间深度差 **2.98×**（CBE-Control 最浅）、doublet 标记率高（QC 后 17–26%，主分析未剔除）、细胞周期 S 期占比在样本间 55–71%。
3. **主要对比（edited vs control）在设计上不可识别。** 4 个 edited 全在 pool 1、4 个 control 全在 pool 2，组别与 pool 完全共线；跨 pool 对比的效应量（40 个基因 |log2FC|>1）与 pool 内可识别对比的中位数（40）相同。⇒ **本轮任何“编辑导致 X”的说法都没有依据**。
4. **已完成 round-1 描述性分析（只给效应量，不给 p 值）**，自审 14/14 PASS，7 张 PDF 图。正式建模卡在客户设计信息（样本独立性、control 定义、两个 pool 的湿实验关系、靶点）。截至本文写作，**未核实客户是否已回复**（邮箱检索接口报错，未能查询）。

## 1. 数据形式

### 1.1 一句话结构

**8 个样本 = 2 个物理 GEX 文库（pool）× 每个文库 4 个 probe barcode。** 所以 `00_fastq/` 里只有 2 套 I1/I2/R1/R2，这是正确的，不是缺文件。

| pool | FASTQ 前缀 | 样本（probe barcode） | 本项目暂定组别 |
| :--- | :---: | :---: | :---: |
| pool 1 | `N1-ABE-N2-ABE-N1-CBE-N2-CBE` | N1-ABE (A-A10)、N2-ABE (A-B10)、N1-CBE (A-C10)、N2-CBE (A-D10) | edited |
| pool 2 | `N1-Control-N2-Control-CBE-Control-ABE-Control` | N1-Control (A-E10)、N2-Control (A-F10)、CBE-Control (A-G10)、ABE-Control (A-H10) | control |

组别是按客户介绍（4 edited + 2 base-editor control + 2 gRNA control）与样本名的**暂定映射**，control 类型、N1/N2 含义均**未经客户确认**（SSOT：[../scripts/0_sample_table.csv](../scripts/0_sample_table.csv)，相应列为 `unconfirmed`）。

### 1.2 FASTQ 各读段是什么

| 文件 | 读长（实测） | 内容 |
| :--- | :---: | :---: |
| I1 / I2 | 10 / 10 nt | library index，只区分 2 个 pool，**不能**拆 8 个样本 |
| R1 | 28 nt | 16 nt GEM barcode + 12 nt UMI |
| R2 | 90 nt | 50 nt 合成探针 + 常量 linker + 10 nt **probe barcode（真正的样本标签）** |

- 样本标签藏在 R2 末端。我方用 Cell Ranger 给出的 probe-BC 序列反查原始 reads，每个 pool 内恰有 4 个 probe barcode，约 96% 的 reads 能归入（Cell Ranger 的 `Valid probe barcodes` 为 97.80% / 97.91%）。
- cell barcode 是 **26 nt**（16 nt GEM + 10 nt probe BC）。同一个 GEM 液滴可含多个样本的细胞，同 pool 内两两样本的 GEM 重叠为 **11.4–17.4%**。⇒ 同 pool 样本之间并非完全独立观测，ambient 背景也是跨样本共享的。

### 1.3 体量与完整性

- 原始目录：`/srv/external_data/gao_projects/47_Liu_Yuan_scRNA_raw/genewiz_30-1371703644_1124/30-1371703644/`（项目内 `raw_data/genewiz_30-1371703644_1124` 是指向它的软链接）。
- 截至 2026-11-25 01:47:18，目录内为 380 个文件（与远端清单 380 一致），8/8 FASTQ md5 OK；`00_fastq/` 约 882.3 GiB，`01_analysis/` 约 114.3 GiB。
- library 级测序量：pool 1 为 72.7 亿 reads，pool 2 为 64.8 亿 reads；sequencing saturation 33.3% / 26.7%。

### 1.4 公司（GENEWIZ）交付物与我方使用的入口

公司用 Cell Ranger 8.0.0 + `Chromium_Human_Transcriptome_Probe_Set_v1.0.1_GRCh38-2020-A`（54,580 条探针 / 19,074 个基因）完成拆样与定量。每个样本都有 filtered / raw feature-barcode matrix、探针级矩阵、molecule_info、metrics_summary。**本地镜像中没有 BAM/CRAM**（config 虽写 `create-bam,true`）。

**我方分析起点 = 8 份 `sample_filtered_feature_bc_matrix.h5`（细胞集合）+ `sample_raw_feature_bc_matrix.h5`（ambient 背景估计）**。公司自带的 cluster-wise DE 是细胞级检验，不作为样本级推断使用。

### 1.5 面板事实（影响 QC 判读）

| 项 | 实测 | 后果 |
| :--- | :---: | :---: |
| 矩阵基因数 | 18,082（面板 19,074，992 个基因全部探针 `included=FALSE`） | 不是全转录组 |
| MT 基因 | 面板 12 个、矩阵 11 个（MT-CO1 探针被排除，MT-ATP8 不在面板） | `pct_counts_mt` 不能套常规 3′ 阈值；实测均值 1.11% |
| MT 基因探针数 | 每基因 1 条，chrM 覆盖仅 600 bp（3.62%） | 常见 mtDNA 致病位点（m.3243、m.8344 等）全部不在探针足迹内 |

## 2. 数据质量

### 2.1 公司指标与我方 QC 结果

| 样本 | pool | 公司 cell calling | 我方 QC 后细胞 | QC 剔除 % | QC 后 median UMI | QC 后 median genes | doublet 标记 %（QC 后） | ambient ρ 中位 |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| N1-ABE | 1 | 15,245 | 12,636 | 17.1 | 55,189 | 8,988 | 21.0 | 0.312 |
| N2-ABE | 1 | 19,027 | 15,496 | 18.6 | 62,532 | 9,265 | 25.7 | 0.262 |
| N1-CBE | 1 | 20,706 | 17,339 | 16.3 | 58,247 | 9,235 | 24.9 | 0.295 |
| N2-CBE | 1 | 15,726 | 12,799 | 18.6 | 68,574 | 9,471 | 21.7 | 0.290 |
| N1-Control | 2 | 20,780 | 17,565 | 15.5 | 70,004 | 9,319 | 26.0 | 0.353 |
| N2-Control | 2 | 20,053 | 17,277 | 13.8 | 67,294 | 9,354 | 24.9 | 0.372 |
| ABE-Control | 2 | 12,027 | 9,773 | 18.7 | 52,488 | 8,686 | 18.4 | 0.289 |
| CBE-Control | 2 | 12,480 | 10,356 | 17.0 | 34,591 | 7,458 | 17.1 | 0.242 |

来源：`output_results/round1_descriptive_1125/` 下的 `13b_per_sample_thresholds.csv`、`13b_two_arms_cellcounts.csv`、`16_pseudobulk_sample_coldata.csv`、`15_ambient_rho_summary.csv`。

### 2.2 质量判断

| 方面 | 实测 | 判定 |
| :--- | :---: | :---: |
| 测序/比对 | Q30 RNA read 96.2%；confidently mapped reads in cells 97.5–98.0%；valid probe barcodes ~97.9% | 好 |
| 细胞复杂度 | QC 后 median genes 7,458–9,471 | 对 293T 属高质量 |
| 深度均衡 | 公司 `Reads in cells` 最大/最小 = **2.98×**；QC 前 median UMI 比 2.36× | **不均衡**，CBE-Control 最浅且是 control 成员 ⇒ 凡涉及它的对比都先怀疑深度 artifact |
| doublet | scDblFinder 标记：QC 前 14.8–22.3%，QC 后 17–26% | 偏高，与 Flex 高上样量一致；主分析不剔除，另备剔除版 |
| ambient | decontX ρ 中位 0.24–0.37 | 含同 pool 其他样本的转录本，不能当单样本 soup 解读 |
| 细胞周期 | S 期 55–71%、G2M 29–44% | 293T 主要结构就是细胞周期；G1 <1% 是 scanpy 打分规则造成的，只能做样本间相对比较 |
| pool 分离 | Harmony 后跨 pool kNN 占比 0.301（完全混合期望 0.500），混合度 0.30→0.60 | 残余 pool 分离无法区分是批次还是生物学（因与组别共线） |

## 3. 已完成的步骤

| 日期 | 步骤 | 产物 / 证据 |
| :--- | :--- | :---: |
| 10-29 | 初版研究计划（数据未到） | [outdated/P47_research_plan_and_review_1029.md](outdated/P47_research_plan_and_review_1029.md) |
| 11-04 | scRNA 最佳实践调研 + 3 个小验证（pseudobulk 导出、DESeq2、Seurat MT%） | [P47_scRNAseq_best_practices_github_survey_1104.md](P47_scRNAseq_best_practices_github_survey_1104.md) |
| 11-21/22 | 环境搭建；开跑前缺陷清单 | [P47_readiness_gaps_1122.md](P47_readiness_gaps_1122.md)、`logs/setup_envs_*.log` |
| 11-22 | 管线验证：公开 pbmc_1k_v3 上 STARsolo vs Cell Ranger（细胞重叠 99.8%，per-cell UMI spearman 0.9998）；chrM 覆盖可行性（maegatk vs 自写审计） | `pipeline_validation_1122/` |
| 11-24/25 | GENEWIZ 数据下载 + 看门狗 + md5 校验 | `logs/download_genewiz_*.log`、`logs/download_watch.log` |
| 11-25 | 数据格式实测（判明是 Flex、R2 是探针、probe-BC 拆样互证、MT 探针足迹） | [../data_format/P47_10x_Flex_data_format_1125.md](../data_format/P47_10x_Flex_data_format_1125.md)、[../data_format/chrM_probe_footprints.csv](../data_format/chrM_probe_footprints.csv) |
| 11-25 | 研究计划更新（两个版本：Codex 版与 Claude Code 版） | [P47_research_plan_and_review_1125.md](P47_research_plan_and_review_1125.md)、[P47_research_plan_and_review_1125_by_CC.md](P47_research_plan_and_review_1125_by_CC.md) |
| 11-25 | round-1 开跑前 decision table | [P47_round1_descriptive_run_decision_table_1125_by_CC.md](P47_round1_descriptive_run_decision_table_1125_by_CC.md) |
| 11-25/26 | round-1 描述性分析链（step 10–19，见下表） | `output_results/round1_descriptive_1125/`、`logs/20_chain_round1_1125.log` |
| 11-26 | 内部描述性报告 | [P47_round1_descriptive_report_1126_by_CC.md](P47_round1_descriptive_report_1126_by_CC.md) |

round-1 各步：

| step | 脚本 | 做了什么 |
| :--- | :--- | :---: |
| 10 | `10_stage_inputs.sh` | 从机械盘一次顺序暂存 8 样本矩阵到 SSD（`staged_inputs_1125/`） |
| 11 | `11_static_precheck.sh` | 0 算力静态扫描：函数→包反查，直接调用 scDblFinder 内部 xgboost 训练 |
| 12 / 12b | `12_load_and_firstlook.py`、`12b_verify_ckpt12.py` | 读入、按 gene_id 合并、加样本前缀；断言细胞数与公司 QC 逐一吻合、barcode 26 nt、MT 基因数 |
| 13a | `13a_doublet_scdblfinder.R` | 逐样本 scDblFinder，只标记 |
| 13b | `13b_qc_mad_filter.py` | 逐样本 3×MAD 过滤（log UMI、log genes 双侧；MT% 上侧），输出剔除审计与逐细胞剔除表 |
| 14 | `14_norm_hvg_integrate_cluster.py` | normalize_total(1e4)+log1p；2,000 HVG（按 pool，只打标记）；PCA→Harmony（batch=pool）；精确 kNN（k=15）；Leiden（res 0.5）→ 11 簇；细胞周期打分；整合指标 |
| 15 | `15_ambient_decontx.R` | 按 leiden 聚类后估 decontX ρ（用 raw 矩阵作背景） |
| 16 | `16_pseudobulk_export.py` | sample 级与 sample×cluster 级 raw-count pseudobulk（<10 细胞的格剔除，共剔 2 格） |
| 17 | `17_descriptive_contrasts.py` | 5 组对比的 log2FC（CPM≥1 于 ≥4 样本，12,782 基因），不建模、不出 p 值 |
| 18 | `18_self_audit.py` | 14 条自审断言 + 伪重复示范 |
| 19 | `19_figures.py` | 7 张 PDF 图（`figures_1125/`） |

## 4. 为什么这么做（rationale）

### 4.1 输入与工程

| 决定 | 理由 |
| :--- | :--- |
| 从公司 Cell Ranger per-sample 矩阵起步，**不重跑 STARsolo** | STARsolo 脚本是为常规 3′/5′ 写的（11-22 已在 pbmc_1k 上验证可用），但 Flex 的 barcode 有 10 nt 在 R2 里、R2 需比对到探针库而非基因组——是结构性不兼容，不是调参能解决的。没有经验证的 FRP 重计数方案前，用 Cell Ranger（10x 官方的 Flex 拆样器）的结果最稳妥。旧脚本保留，不删除 |
| 用 filtered 矩阵定细胞，不自行按 UMI 阈值切 raw | Cell Ranger 的 cell calling 是统计检验；用阈值替代会错判约 6.8% 的细胞，且偏向低 RNA 细胞 |
| 保留 raw 矩阵 | 它是 ambient 估计的唯一原料 |
| 先顺序暂存到 SSD、线程上限 16 | `/srv/external_data` 是机械盘，当时 P46 正在同盘拷贝，并发读是负优化；全机 28 核预算要与 P46 共享 |
| 开跑前静态扫描 + 阳性对照断言（细胞数、26 nt、MT 数、feature_types） | 这几类错误不会报错，只会产出“看起来合理”的结果；例如 MT 前缀写错会让 MT% 全 0 被读成“质量很好” |

### 4.2 QC

| 决定 | 理由 |
| :--- | :--- |
| 逐样本 MAD 自适应阈值，不用全局固定阈值 | 样本间深度差 2.98×，固定阈值会整体削掉浅样本（CBE-Control）；逐样本阈值只剔除各自分布里的离群细胞 |
| MT% 只做上侧 3×MAD，不套“>20%”之类常规阈值 | Flex 面板只量化 11 个 MT 基因，MT% 均值仅 1.1%，与常规 3′ 数据不可比 |
| doublet 只标记、不在主分析剔除，同时保留剔除版细胞数 | 293T 是同质细胞系，scDblFinder 在同质群的 recall 只有约 0.41–0.46（11-04 阳性对照实测），标记本身不够可靠；双臂保留，建模时两臂都跑，看结论是否依赖于此 |
| 每条过滤都输出剔除数与原因、逐细胞剔除表 | 全局 §2A：不输出“被过滤的是什么、过滤了多少”，就不能声称某类证据不存在 |

### 4.3 结构分析

| 决定 | 理由 |
| :--- | :--- |
| Harmony 以 pool 作批次 | pool 是唯一已知的技术批次；同时用“跨 phase kNN 占比”监控细胞周期结构没有被整合抹掉（0.159→0.157，保留） |
| HVG 只打标记，不子集化 | 子集化不可逆，后续 pseudobulk 需要全部基因 |
| 精确 kNN（sklearn），不用默认 pynndescent | 11-26 实测：默认近似近邻同 seed 也不可复现，leiden 簇数在 9/10/11 间漂移（ARI 0.71–0.86）；改为精确 kNN 后两遍标签完全一致 |
| 不做细胞类型注释 | 293T 是单一细胞系，主轴预期是细胞周期；不把 UMAP 上的分离读成细胞类型或编辑效应 |
| ambient ρ 在聚类之后估计，背景细胞判据独立于被测基因 | 用被测基因自身分位数圈背景会循环论证、结果恒为 0（proj22 实测教训） |

### 4.4 为什么只给效应量、不给 p 值

三条独立理由，任意一条都足够：

1. **n 不足**：每个条件最多 n=2，最可能是 8 个条件各 n=1，低于 n≥3 的推断门槛。
2. **完全共线**：edited/control 与 pool 1/pool 2 一一对应，无桥接样本，统计校正无法识别处理效应。
3. **独立性受损**：同 pool 样本共享 GEM（重叠 11–17%）与 ambient。

并用本数据自证细胞级 p 值不可用：同一样本随机对半 → FDR<0.05 显著基因 **0** 个（检验本身没失控）；同条件两个样本（N1-Control vs N2-Control）→ **10,850** 个。即细胞级 p 值衡量的是“样本与样本不同”，不是处理效应。

因此 pseudobulk 只算 CPM 下的 log2FC，并且只在 **pool 内**构造可识别对比（ABE vs CBE、guide N1 vs N2、editor-only vs gRNA-only）；跨 pool 的 edited vs control 明确标为 `CONFOUNDED`，单独与 pool 内对比的量级比较。

### 4.5 可复现与留痕

| 做法 | 理由 |
| :--- | :--- |
| 固定 seed 20261125，自审含“同进程两遍 kNN 逐元素一致、leiden 两遍完全一致” | 单轮 exit=0 证明不了结果确定 |
| 身份对齐断言（per-cell 表、ρ、pseudobulk 与 checkpoint 细胞集合逐名核对） | 防止按位置拼接导致的静默错位 |
| 每次修正前把旧版产物与脚本归档到 `superseded_for_comparison/` | 新旧可直接 diff；共 3 处归档：kNN 不可复现的 v1 产物、两版图件脚本、两版旧图 |

## 5. 没做 / 不能做的事

| 事项 | 状态 | 原因 |
| :--- | :---: | :---: |
| 碱基编辑判定（ref/alt、编辑率、已编辑细胞分型） | **不可评估** | Flex 读的是探针；结论是“本数据不可判定”，**不是**“未检出编辑” |
| 探针信号下降作为编辑间接证据 | 不做 | chrM 覆盖仅 3.62%，MT 基因每基因 1 条探针，无基因内对照，“探针失效”与“表达下降”无法区分 |
| edited vs control 的显著性 / 归因 | 不做 | 见 §4.4 |
| 通路结论性解读 | 不做 | 只有可识别的对比才可做探索性通路分析；目前设计未明 |
| 深度匹配（下采样）敏感性、doublet 剔除臂的对比 | **尚未做** | 计划在设计信息到位、进入建模时一起跑；pool 2 内 editor-only vs gRNA-only 的 956 个基因（本轮最大信号）在做完这两项前不能解读，它同时与深度差和 S 期占比差（8–16 个百分点）混在一起 |
| 客户报告与交付目录 | 未生成 | 正式结论依赖设计信息 |

## 6. 待解锁信息与需要你判断的事

**客户需提供的设计信息**（与 [P47_research_plan_and_review_1125.md](P47_research_plan_and_review_1125.md) §5 一致，本文不新增）：8 个样本是独立培养、克隆还是技术重复，以及 N1/N2 指什么；4 个 control 各含什么构建体、应与谁比较；两个 pool 是否是不同 GEM/建库批次，有无桥接样本；靶点是 mtDNA 还是核基因、坐标与预期转换，是否另有 DNA amplicon/genotyping 数据。靶点坐标到位后，可用 [../data_format/P47_10x_Flex_data_format_1125.md](../data_format/P47_10x_Flex_data_format_1125.md) §3.3 的命令 10 秒判定它是否落在探针足迹内。

**项目归属**：中心 SSOT 中 P47 主记录归 Codex；round-1 描述性分析是 11-25 用户指示 Claude Code 执行的，单独登记，已完成，当前无运行中的分析进程。

**一项此前已提出的安全事项**（详见 [P47_research_plan_and_review_1125_by_CC.md](P47_research_plan_and_review_1125_by_CC.md) §6）：`client_materials/1_initial_introduction.txt` 含明文 sFTP 凭据且已进 git 历史，处置方式待你决定。

## 7. 事实来源索引

| 内容 | 权威文件 |
| :--- | :--- |
| 样本信息 SSOT | [../scripts/0_sample_table.csv](../scripts/0_sample_table.csv) |
| 数据格式与面板实测 | [../data_format/P47_10x_Flex_data_format_1125.md](../data_format/P47_10x_Flex_data_format_1125.md) |
| round-1 运行口径 | [P47_round1_descriptive_run_decision_table_1125_by_CC.md](P47_round1_descriptive_run_decision_table_1125_by_CC.md) |
| round-1 结果解读 | [P47_round1_descriptive_report_1126_by_CC.md](P47_round1_descriptive_report_1126_by_CC.md) |
| 全部数值产物 | `/home/gao/projects_2026Q4/47_Liu_Yuan_scRNA/output_results/round1_descriptive_1125/`（41 个文件 + `figures_1125/` 7 个 PDF） |
| 自审 | `output_results/round1_descriptive_1125/18_self_audit.csv`（14 条全 PASS） |
| 旧版对照 | `superseded_for_comparison/`（含 README） |
