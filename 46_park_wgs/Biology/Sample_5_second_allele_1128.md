# Sample_5 的第二个 copy 到底是什么 —— 8 bp deletion，不是 ~210 bp

**文档日期：** 2026-11-28  
**项目：** P46 / 46_park_wgs（Yeji Park，Dual Cut，hTERT RPE-1 十克隆 WGS）  
**性质：** 内部说明文档（不进客户交付目录）  
**配图：** [Sample_5_second_allele_1128.pdf](Sample_5_second_allele_1128.pdf) ／ [同图 PNG](Sample_5_second_allele_1128.png)（3 panel，A 示意 / B 实测深度 / C 读段计数）

---

## 结论（一句话）

**Sample_5 的第二个 copy 只少了 8 bp，不是少了 ~210 bp。** 它在 CUT1 处带一个 **8 bp deletion**
（chr3:195,542,947–195,542,954），在 CUT2 处完全完整；**202 bp 的缺失在第一个 copy 上**。
"**210 bp**" 这个数是 **202 + 8**，即**整个克隆两个 copy 加起来**被删掉的碱基数，
**不是任何单个 copy 的缩短量**。

三种可能的模型与实测的对应关系如下，**只有模型 ①与数据相符**：

| 模型 | 预期的 Δ202 区间深度 | 预期的 CUT2 clean read | 实测是否成立 |
| :--- | :---: | :---: | :---: |
| ① copy 1 = Δ202，copy 2 = Δ8（**本文结论**） | ≈ 半深度（只剩 copy 2） | 有（copy 2 在 CUT2 完整） | **成立**：24×／43×≈0.57，CUT2 有 13 条 |
| ② 两个 copy 都缺 ~200 bp（= "copy 2 也缩短 210 bp"） | ≈ 0 | 0 条 | **不成立**：若成立应与 Sample_7 一样全为 0 |
| ③ 同一个 copy 上串联两个 deletion（202 + 8） | ≈ 半深度 | 有 | **不成立**：两事件足迹重叠 7 bp，且 13+12 条读段互斥（见 §3.3） |

> **直接的反证在 panel B**：Sample_7 是真正的两 copy 都 Δ202 的克隆，它在该区间深度为 **0**；
> Sample_5 在同一区间是 **24×（≈ 本底 43–45× 的一半）**。如果 Sample_5 的第二个 copy 也少了
> ~210 bp，这段深度必须接近 0 —— 实测不是。

---

## 1. 第二个 copy 的精确描述

| 项目 | copy 1 | copy 2 |
| :--- | :---: | :---: |
| 事件 | 202 bp deletion（跨 CUT1–CUT2） | **8 bp deletion（只在 CUT1）** |
| 缺失区间（GRCh38） | chr3:195,542,948–195,543,149 | chr3:195,542,947–195,542,954 |
| 两侧保留碱基 | 195,542,947 ／ 195,543,150 | 195,542,946 ／ 195,542,955 |
| microhomology | 1 bp（C） | **0 bp（表示唯一，无等价写法）** |
| 定长依据 | junction read 序列（13 条） | read 的 CIGAR `D 8`（13 条） |
| CUT2 处状态 | 已缺失 | **完整**（13 条 clean read 跨过） |
| 编码后果（预测） | 移除 start codon + 前 26 个密码子 | c.72_79del，读框自第 25 个 residue 起改变 |

坐标换算用的注释：GENCODE v45，`PPP1R2` transcript **ENST00000618156.5**，minus strand，
exon 1 = chr3:195,542,904–195,543,325，CDS 起点 = start_codon chr3:195,543,023–195,543,025。
故 c.1 对应 chr3:195,543,025，c(p) = 195,543,025 − p + 1 ⇒ 缺失段 195,542,947–195,542,954 = **c.72–c.79**。

**两个 copy 都失去正常蛋白，但事件不同** —— 这正是报告里 "not two identical deletions" 的含义。
预测产物长度（45 aa vs 正常 205 aa）来自交付报告 §8.3 第 10 条，**是注释推导的预测，本项目未测蛋白或 RNA**。

---

## 2. "210 bp" 这个数字的来源

202（copy 1）+ 8（copy 2）= **210**，是**克隆层面两个 copy 合计**被删掉的碱基数。

- 若写成"第二个 copy 缩短了 ~210 bp"，等于把**合计数安到了单个 copy 上**，与 panel B 的半深度平台直接冲突。
- 若写成"该克隆共删除 210 bp"，**数字本身没错**，但容易被读成一个连续的 210 bp 缺失 ——
  实际是两个分处不同 copy、长度相差 25 倍的独立事件。
- **本项目文档中此前从未出现过 "210"**（`grep -rn "210" docs/ custom_research_report_2026112*/` 命中 0 处）；
  内部记录 `docs/P46_research_record_1125.md:133` 与两版交付报告写的都是"一条 Δ202 + 一条 CUT1 处 8 bp 缺失"。

---

## 3. 支持结论的四条独立证据

### 3.1 逐碱基深度（panel B，最直观）

| 位置段 | Sample_5 实测深度 | 解释 |
| :--- | :---: | :--- |
| 左侧 flank（195,542,600–195,542,900） | 中位 44× | 两个 copy 都在 |
| 195,542,947（CUT1 左侧保留碱基） | 25× | 只剩 copy 1（copy 2 在此处已缺） |
| **195,542,948–195,542,954（7 bp）** | **0×**（仅 1 个碱基有 1 条） | **两个 copy 都缺这 7 bp** |
| 195,542,955–195,543,148（**194 bp**，半深度段） | 中位 24×（18–33×） | **只剩 copy 2** ⇒ copy 2 保住了这一大段 |
| 195,543,149 起（右侧） | 51× 起回到满深度 | 两个 copy 都在 |

> **194 还是 195？** 半深度段实测 **194 bp**（195,542,955–195,543,148）；按 junction 表示法算出的
> "copy 2 在 Δ202 区间内保留量"是 **195 bp**。差的 1 bp 就是 junction 处的 microhomology，
> 原因见 §4.2 ——**两个数不冲突，分别属于两种口径**。

- 对照：**Sample_7**（两 copy 均 Δ202）同区间中位 **0×**；**Ctr_1**（未编辑）比值 **1.16**；
  **Sample_3**（单等位）比值 **0.44**。Sample_5 的比值 **0.545** 属于"单 copy 缺失"那一档。
- 交付表里的同一事实：`on_target/ontarget_summary.tsv` 的 `del_interval_depth_norm = 0.566`、
  `f_del_from_depth = 0.434`、`local_baseline_depth_samtools = 43.0`。

### 3.2 跨切点读段的分类（panel C）

| 切点 | clean spanning | 带 Δ8 的 spanning | Δ202 junction reads |
| :--- | :---: | :---: | :---: |
| CUT1（195,542,947） | **0** | **12** | 13 |
| CUT2（195,543,149） | **13** | 0 | 13 |

- CUT1 **一条 clean read 都没有** ⇒ **两个 copy 都在 CUT1 被切过**；
- CUT2 有 **13 条 clean read 且 0 条带 indel** ⇒ **第二个 copy 在 CUT2 完好无损**，
  它不可能是"缺了 ~210 bp 跨越两个切点"的 copy。

### 3.3 两类读段互斥，且两事件的足迹重叠

- 13 条 Δ202 junction read 与 13 条带 `D 8` 的 read **读段名零交集**（脚本内已写成断言）；
- Δ202 的缺失区间（195,542,948–195,543,149）与 Δ8 的缺失区间（195,542,947–195,542,954）
  **重叠 7 bp**。同一条 DNA 分子不可能把同一段碱基删两次 ⇒ **两事件必然分处两个 copy**，
  模型 ③（串联在同一 copy 上）在结构上就不成立。

### 3.4 两条证据链彼此独立

深度来自**所有比对读段的覆盖**，junction/CIGAR 来自**单条读段的序列与比对形状**；
两者分别给出"copy 2 保住了 195 bp"与"copy 2 在 CUT1 少 8 bp、CUT2 完整"，结论一致。

---

## 4. 两个必须说清的口径问题

1. **12 条还是 13 条？** 两个数都对，口径不同：**13** 条读段的 CIGAR 带这个 `D 8`；其中 **12** 条
   同时满足"起止跨过切点 ±15 bp 且 soft-clip 合格"的 spanning 判据，交付报告 §7.1 用的是后者。
   panel C 画的是 12（与报告同口径），**不混用**。
2. **202 bp 还是 201 bp？** 缺失长度**只能由 junction read 的序列确定 = 202 bp**。
   逐碱基深度给出的"非满深度段"是 195,542,948–195,543,148 = **201 bp**，差的那 1 bp 正是
   junction 处的 **1 bp microhomology（C）**——这是深度法的固有偏差（`深度段 = 真实长度 − MH`），
   **不是两个互相矛盾的测量**。Δ8 侧 microhomology = 0，因此 8 bp 这个数没有同类歧义。
   相关历史教训见 `[[feedback_depth_cannot_measure_deletion_length]]`。

---

## 5. 这份数据**不能**回答的

- **不能**给出 copy 2 上 8 bp 缺失的 Sanger 级独立确认 —— WGS 读段一致，但属同一次测量；
- **不能**判断两个 copy 各自是否仍产生蛋白（本项目未测蛋白/RNA，45 aa 是注释预测）；
- **不能**排除同一 copy 上离切点 >10 bp 处另有小 indel（本次 indel 谱只扫切点 ±10 bp）。

**要确认 copy 2，做这一件事即可**：用跨 CUT1 的引物 PCR + Sanger（或 TOPO 克隆后测单分子），
直接读出 8 bp 缺失的序列 —— 与交付报告 §8.4 已列的建议一致。

---

## 6. 要你判断的事

1. **看图**：[Sample_5_second_allele_1128.pdf](Sample_5_second_allele_1128.pdf)（1 个文件，3 个 panel）。
   **看什么**：panel B 中 Sample_5（橙）在浅青区间是否明显停在 ≈24×、而 Sample_7（蓝）是否贴着 0 ——
   这是"copy 2 没有缺 ~210 bp"的全部要害。
2. **定口径**：交付报告 §2 Sample_5 那一句**我还没有改**，等你定：
   - **(a)** 保持"两个不同事件、各占一个 copy"，并补一句"两处合计移除 210 bp"；
   - **(b)** 只保持现状不提 210；
   - **(c)** 你另有写法。
   **告诉我 a/b/c 即可**，我改 §2 并同步 §7.1、§8.1 的措辞，再跑 `scripts/34_check_report.py`。

---

## 7. 复现与数据出处

| 内容 | 路径 / 命令 |
| :--- | :--- |
| 出图脚本 | `scripts/20261128/40_fig_sample5_second_allele.py`（conda env `regular_bioinfo`） |
| 深度 | `samtools depth -a -Q 20 -r chr3:195542600-195543500 <BAM>`，BAM 见 `/srv/external_data/gao_projects/46_park_wgs_bam/stage0_20261121/bam/` |
| 读段计数 | `custom_research_report_20261127/on_target/ontarget_summary.tsv` |
| Δ8 逐读段记录 | `custom_research_report_20261127/on_target/indels_near_cutsites.tsv` |
| Δ202 junction 读段 | `custom_research_report_20261127/on_target/junction_reads.tsv`、`junction.tsv` |
| 注释 | `/Work_bio/references/Homo_sapiens/GRCh38/human_gencode_v45/gencode.v45.annotation.gtf` |
| 原始判读记录 | `docs/P46_research_record_1125.md:133` |
