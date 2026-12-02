# Cas9 trace reads 的来源判定 —— 客户 2026-12-01 提问的回答依据

**日期**：2026-12-01
**撰写**：Zhen Gao / Claude Opus 5.5（内部文档，不进交付目录）
**物种 / 材料**：Homo sapiens (GRCh38)；RPE-1 53BP1-FFR-mCherry monoclonal，10 个克隆的 gDNA
**触发**：客户 Yeji Park 2026-12-01 23:37 UTC 来信：她实验室没有任何 Cas9 plasmid 或含 Cas9 的 DNA，
问是否有别的含 Cas9 的样本与她的样本一起处理或测序。

---

## 1. 结论（先给结论）

1. **这批 Cas9 reads 是 trace，不可能是克隆自身携带的序列。** 10 个克隆的 Cas9 CDS 都在
   **0.000–0.231 copies per diploid genome**；最高的 Sample_2 相当于**每 9 个基因组才有 1 个 Cas9 分子**。
   交付报告 §7.4 的结论（"Cas9 plasmid 不存在"）**不变、不需要修正**。
2. **来源有三条候选路径，用现有序列数据只能收窄、不能定案。** 最可查的一条是同一 flowcell 上
   其他订单的 library（需向测序方询问），但 index 结构使这条路径的先验概率偏低（见 §4.1）。
3. **"Cas9 DNA" 不等于 "Cas9 plasmid"：客户自己上一轮送检的 reference 细胞系就带整合的
   Cas9-EGFP construct（P31 实测 1.17 copies/genome, 95% CI 0.90–1.43）。** 这一条足以解释
   本轮量级的 trace，而且不要求她实验室存有任何质粒 —— 这是回信里最该写进去的那句话。

**唯一需要用户决定 / 执行的事**：是否向测序方（WALKUP-21683 所在 facility）询问该 run 内
其他 library 是否含 SpCas9 序列。草稿里已写"I will ask the sequencing facility"，若不打算问，
这句必须删掉。

---

## 2. 实测事实（可复核）

证据表：[`custom_research_report_20261130/vector/pMSCV_only_copies.tsv`](../custom_research_report_20261130/vector/pMSCV_only_copies.tsv)
read 级统计由 `analysis/stage3_pMSCVonly_v3_20261127/bam/<sample>.pMSCVonly.bam`
区间 `pMSCV_Cas9_EGFP:1476-5576`（Cas9 CDS，4,101 bp）现场点算（2026-12-01）。

| sample | Cas9 copies/diploid | Cas9 mean depth | breadth (%) | reads (`-F 0x904`) | distinct start 位点 | shared_backbone copies | 本轮 lane |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Sample_2 | 0.231 | 4.44 | 83.2 | 132 | 104 | 3.799 | 4 |
| Sample_1 | 0.097 | 2.14 | 63.2 | 73 | 53 | 1.752 | 4 |
| Sample_6 | 0.056 | 0.91 | 31.7 | 28 | 23 | 30.10 | 5 |
| Ctr_2 | 0.018 | 0.36 | 8.6 | 12 | 6 | 4.683 | 4 |
| Ctr_1 | 0.003 | 0.07 | 5.9 | 2 | 2 | 0.714 | 4 |
| Sample_3 | 0.003 | 0.07 | 4.9 | 2 | 2 | 9.440 | 5 |
| Sample_4 | 0.003 | 0.07 | 4.0 | 2 | 2 | 0.889 | 5 |
| Ctr_3 | 0.000 | 0.00 | 0.0 | 0 | 0 | 0.628 | 4 |
| Sample_5 | 0.000 | 0.00 | 0.0 | 0 | 0 | 0.584 | 5 |
| Sample_7 | 0.000 | 0.00 | 0.0 | 0 | 0 | 0.538 | 5 |

补充实测：

| 事实 | 数值 / 内容 | 出处 |
| :--- | :--- | :---: |
| Cas9 reads 的 MAPQ | 全部 60（Sample_1/2/6/Ctr_2 均值 60） | 现场 `samtools view` |
| reads 在 CDS 内的分布 | distinct start 位点数 ≈ reads 数的 0.72–0.82（Sample_2: 104/132），breadth 31–83% ⇒ **沿 4.1 kb 分散，不是堆在一处** | 同上 |
| Cas9 占 library 的比例 | Sample_2: 132 reads / 560,871,311 read pairs ≈ **1.2 × 10⁻⁷**（约每 800 万条 read 一条） | `scripts/0_sample_table.csv` 的 `vendor_read_pairs` |
| Cas9 与 backbone 不同步 | Sample_3 backbone 9.44 copies 而 Cas9 0.003；Sample_6 backbone 30.1 而 Cas9 0.056 ⇒ **两者不是同一个 free-DNA pool** | 上表 |
| 阳性样本跨 lane | Sample_1/Sample_2 在 lane 4，Sample_6 在 lane 5 ⇒ 不是单 lane 事件 | `scripts/0_sample_table.csv` |
| 同 run 其他 library | flowcell `25FGWWLT4` lane 4+5 除本项目 10 个 WGS 外还有 **19 个 RNA + 3 个 SCR + 3 个 SEQ = 25 个**其他订单 library | `/srv/external_data/gao_projects/46_park_wgs_raw/WALKUP-21683/SampleSheet_hsa.csv` |
| index 结构 | 10 个 WGS library **共用同一 i5**（sheet 写 `CGAGATCT`，fastq header 为其反向互补 `AGATCTCG`），只有 i7 不同 | 同上 + fastq header |
| facility 的 index hopping 指标 | `Reports/Index_Hopping_Counts.csv` **只有表头、无数据**（该指标未计算） | `.../fastq/Reports/` |
| 客户本轮的递送方式 | RNP（Cas9 蛋白 + caged gRNA 体外预组装，nucleofection 单次），**本轮未转入任何 Cas9 质粒**（客户 2026-11-09 邮件确认） | `docs/P46_research_record_1125.md` L32 |
| 上一轮（P31）客户 reference 细胞系 | `RPE1_WT_Ctr` 带**整合的** Cas9-EGFP construct **1.17 copies/genome（95% CI 0.90–1.43）**；编辑系为 0.00（≤0.05） | `31_Yeji_Park_RPE1_CRISPR_dual_cut_wgs/custom_research_report_20260828/Dual_Cut_Project_WGS_0828.md` §7.5 / L299 |

### 2.1 一条被我自己否掉的证据（别再用）

`stage3_pMSCVonly_v3_20261127/bam/*.pMSCVonly.bam` 是**单端重比对**产物
（header: `bwa-mem2 mem ... -` 后接 `samtools view -b -F 0x904`；`flagstat` 显示
`0 paired in sequencing`、`0 duplicates`）。所以这些 BAM 里的
**proper-pair 比例与 duplicate flag 恒为 0，没有任何信息量** —— 我最初想用"无 duplicate 堆叠
⇒ 不是 amplicon"，**该推理不成立，已删除**。可用的只有：read 数、distinct start、breadth、
MAPQ、copy number。若日后要判断 amplicon vs 完整分子，必须回到 human-aligned BAM 或原始 FASTQ。

---

## 3. 为什么"克隆自身不携带 Cas9"是硬结论

- copies per diploid 的口径：`2 × (元素 mean depth / 全基因组 mean depth)`。Sample_2 的 Cas9
  是 4.44/38.49 × 2 = 0.231。**整合或游离于细胞内的一份拷贝必然 ≥1 copies/diploid**；
  0.231 意味着这段 DNA 只存在于 library 的少数分子里，而不是存在于每个细胞里。
- Cas9 CDS 4,101 bp 是本次筛查里最长的 construct-unique 元素，**统计上最不容易被采样噪声骗**
  （P31 报告 §关于 sampling error 的那段同一逻辑）。
- 这段序列在 GRCh38 上没有同源（P31 的 tile-mask 实测：mCherry construct 被 mask 1,710 bp，
  **Cas9 construct 被 mask 0 bp**），所以不存在"宿主本底被误读成 Cas9"的路径。

---

## 4. 三条候选来源与各自的判据

### 4.1 同 run 其他 library 的 cross-talk（可向测序方核实）

- **支持**：同 flowcell 两条 lane 上有 25 个其他订单 library，其中 3 个 `SCR` 命名（可能是
  screen / amplicon 类，amplicon library 分子浓度极高，是经典的污染源）。SampleSheet 的
  `Chemistry,Amplicon` + `Assay,Nextera XT` 说明该 run 混有 amplicon 性质的 library。
  **⚠ 这些只是命名与 run 参数推断，我们没有这些 library 的内容信息，不得对客户断言它们含 Cas9。**
- **反对**：10 个 WGS library 共用 i5，只有 i7 不同。**外来 library 要被错分到我们某个样本，
  必须两个 index read 同时读成我们的组合**，概率远低于单 index 事件。
- **可做的核实**：问 facility ——（a）该 run 内是否有 library 含 SpCas9 序列；
  （b）这 10 个 library 的 prep 是否与此类材料共板/共台。**对外询问须用户决定。**

### 4.2 DNA handling 阶段的 trace carryover（最省假设的一条）

- 客户说实验室没有 Cas9 质粒 —— **按原话接受，不质疑**。但**含 Cas9 的 DNA 不必是质粒**：
  她上一轮送检的 `RPE1_WT_Ctr` 本身就带整合的 Cas9-EGFP construct（1.17 copies/genome）。
  那条细胞系（及其衍生物）的 gDNA 只要以 10⁻¹ 量级混入，就足以产生本轮观察到的 trace。
- **量级自检**：0.231 copies/diploid ≈ 把 1.17 copies/genome 的那条细胞系 DNA 掺入约 20%？
  **不对 —— 不要这样算**：0.231 copies 的 Cas9 若全部来自该细胞系的 gDNA，则同时会带入约
  等量的人类基因组 DNA，而本项目所有样本是同一细胞系，这部分**在人类 reads 里无法分辨**。
  所以此路径既不能被证实也不能被排除；identity/contamination 分析（`identity/contamination.tsv`
  报无可检出的 cross-individual contamination）只排除**不同个体**来源，对同系细胞无分辨力。
- ⇒ 回信里这条只能写成"足以解释"（sufficient），**不能写成"就是这个原因"**。

### 4.3 亲本培养史里残留的 free plasmid

- 已实测：所有 10 个克隆都有 plasmid backbone 的 **free DNA**（0.538–30.1 copies，§7.4），
  即这批材料里确有残留质粒。但 **Cas9 与 backbone 的量不同步**（§2 表），
  所以若 Cas9 来自质粒，那是**另一个**质粒，而不是 backbone 所代表的那一个。

---

## 5. 对交付内容的影响：无

| 受影响？ | 项目 | 理由 |
| :--- | :--- | :--- |
| 否 | 10 个克隆的 genotype（§7.1） | 由 human-aligned reads 的 junction + 深度判定，与 vector reads 无关 |
| 否 | off-target 筛查（§7.2） | 同上，且候选位点都在 GRCh38 上 |
| 否 | variant burden / SV（§7.3） | 同上 |
| 否 | §7.4 的 Cas9 结论 | 原文已写成 copy number 区间 0.000–0.231 + "plasmid 不存在"，**trace 的存在与该结论一致** |
| 需补一句？ | §7.4 的措辞 | 现版只说"plasmid is not present"，没解释"为何仍有少量 reads"。**客户正是在这一点上提问** ⇒ 建议下一版（若用户决定开新版本）在 §7.4 加一句 trace 口径说明。**本轮不擅自改已冻结的 1130 交付目录。** |

---

## 6. 我的判断与推理（与上面的实测事实分开）

- **最可能**：§4.2（含 Cas9 的 gDNA 在 DNA 处理环节 trace carryover）与 §4.1（同 run cross-talk）
  并列，前者需要的假设更少。证据不足以排序，所以回信按 1/2/3 并列给出而不排名。
- **我刻意没写进回信的东西**：`SCR` 这三个 library"可能是 CRISPR screen"纯属命名推断，
  一旦写进对外邮件就是把别的订单的内容推测成事实 —— 不写。
- **争议点 / 用户可能不同意的地方**：回信第 1 条里我主动说出了"同 flowcell 上有 25 个其他订单的
  library"。这是如实回答她的问题（她问的就是"是不是有别的样本一起测"），但也等于向客户披露了
  我方 run 的混样结构。**若用户认为不宜披露，删掉括号内的构成、只保留"我会向测序方核实"即可。**

---

## 7. 待办

| 事项 | 由谁 | 状态 |
| :--- | :--- | :---: |
| 回信草稿已进 Gmail Drafts（thread `1a22e2876bc0eaae`，只收件 Yeji，按她 11-30 的要求不含 PI） | agent 已完成 | 待用户逐字过目后由用户发出 |
| 向测序 facility 询问该 run 是否含 Cas9 library | 用户决定 | 未执行 |
| §7.4 补 trace 口径说明 | 等用户决定是否开新版本 | 未执行 |
