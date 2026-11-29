# "segregating with the edit"：编辑组与对照组谱系不同，组间差异只能写成"与编辑共分离"

**文档日期：** 2026-11-29
**项目：** P46 / 46_park_wgs（Yeji Park，Dual Cut，hTERT RPE-1 十克隆 WGS）
**性质：** 内部说明文档（不进客户交付目录）
**解释对象：** 交付报告 §2 的一段话，[Dual_Cut_Project_WGS_1127.md:55-61](../custom_research_report_20261127/Dual_Cut_Project_WGS_1127.md#L55-L61)
**数据依据：** [chr12p_copy_number_1128.md](chr12p_copy_number_1128.md)（本文所有数字都来自那份文档，这里不重新计算）

---

## 结论

**7 个编辑克隆和 3 个对照克隆来自亲本培养里两个不同的亚群：编辑组 chr12p 有 4 个拷贝，对照组只有 2 个。
"是否编辑"和"属于哪个谱系"在这 10 个克隆里完全重合（confounded），两组之间的任何差异都分不清是哪一个造成的。**
所以报告全文写 **"segregating with the edit"**（与编辑共分离），不写 "caused by the edit"（由编辑引起）。
3 个对照克隆在这一点上完全一样，挑其中哪几个当对照都配不平，这个混杂没法靠选子集消除，只能如实写出来。

**打个比方**：比较一种药的效果，用药组却全是另一个品系的老鼠。看到差异时，说不清是药的作用还是品系的作用；
对照组里也找不到同品系的老鼠可以换进来。

---

## 1. 原文逐句拆解

原文（报告 §2，第 55–61 行）：

> The most likely explanation is that the two sets of clones were drawn from different subpopulations of the
> parental culture. Any difference between the two groups therefore travels with lineage as well as with
> editing, and is reported throughout as **"segregating with the edit"** rather than as "caused by the edit."
> The three control clones are equivalent to one another on this point — each carries two copies of chr12p,
> and outside chromosome 12 each shows one to five copy-number segments against the ten-clone median — so the
> mismatch cannot be removed by selecting a subset of them.

| 原文 | 意思 | 依据 |
| :--- | :---: | :---: |
| drawn from different subpopulations of the parental culture | 两组克隆取自亲本培养的不同亚群 | 编辑组 chr12p 4 拷贝、对照组 2 拷贝，7/3 完全分离；按随机挑克隆算，最有利情形下概率也只有 0.22%（chr12p 文档 §4） |
| travels with lineage as well as with editing | 组间差异既跟着编辑走，也跟着谱系走，两者重合、拆不开 | 同上 |
| "segregating with the edit" rather than "caused by the edit" | 只承认相关（差异和编辑状态一起出现），不声称因果 | 下面第 2 节 |
| each carries two copies of chr12p | 3 个对照克隆的 chr12p 都是 2 拷贝，没有哪一个像编辑组那样是 4 拷贝 | 12p/12q 深度比：Ctr_1 1.02、Ctr_2 0.99、Ctr_3 0.99；BAF 0.417–0.423（chr12p 文档 §2） |
| outside chromosome 12 … one to five copy-number segments | 12 号染色体以外，每个对照克隆相对十克隆中位数各有 1–5 个拷贝数片段：没有哪个特别"干净"，也没有哪个特别"脏" | `cnv_per_sample.tsv`：Ctr_1 1 个、Ctr_2 5 个、Ctr_3 1 个（chr12p 文档 §5.1） |
| cannot be removed by selecting a subset of them | 3 个对照克隆在这一点上完全一样，不存在一个能和编辑组核型对上的子集 | 上面两行合起来 |

---

## 2. 为什么必须分开"共分离"和"由……引起"

| 说法 | 它声称什么 | 本数据是否支持 |
| :--- | :---: | :---: |
| **segregating with the edit**（与编辑共分离） | 差异和编辑状态一起出现、一起分组 | **支持** |
| caused by the edit（由编辑引起） | 编辑就是原因；这要求两组除编辑以外其他条件都相同 | **不支持**：两组的 chr12p 拷贝数不同 |

"共分离"借的是遗传学的用法：一个表型和一个标记在家系里总是一起传递，只说明两者连锁或相关，
并不证明这个标记就是致病位点。这里是同一个逻辑，"标记"是编辑状态，"连锁的另一个因素"是谱系。

---

## 3. 为什么要特意说"chromosome 12 以外"

报告只引用 chr12 以外的 CNV 片段数，是因为 chr12 上的调用数会误导人：

- 对照组的总调用数是 24–46 个，几乎全落在 chr12。
- 原因是参考基线取十克隆中位数，而 10 个克隆里有 7 个 chr12p 是 4 拷贝，中位数被拉向 4 拷贝；
  2 拷贝的对照相对这个基线就显示成 loss。
- **这是基线的组成效应，不说明对照克隆质量差。**

所以比较"对照克隆彼此是否等价"时只看 chr12 以外。在那里，3 个对照克隆各有 1–5 段，彼此相当。

---

## 4. 需要知道的限定

1. **"two copies of chr12p" 对 12p 的 95.3% 成立。** chr12:24,300,000–25,980,000（1.68 Mb，含 KRAS）
   在 3 个对照克隆里都是 3 个拷贝（chr12p 文档 §3）。这个例外 3 个对照完全一致，所以不影响
   "三者等价、挑不出子集"这个结论。它说明两组的拷贝数历史互不相容，反而加强了"不同亚群"这个解释
   （chr12p 文档 §3.3）。报告里这句话要不要补限定，还在等你决定 a / b / c（chr12p 文档 §7 第 2 条）。
2. **"不同亚群"是推断，不是实测。** 本项目没有亲本样本，也没做核型。确认方法是对亲本培养和两组克隆
   各做核型，或对 chr12p 与 KRAS 区间做 digital PCR，与报告 §8.4 的建议一致。
3. **混杂影响的是什么：**
   - **不受影响**：逐克隆的 chr3 `PPP1R2` 基因型判读，它只用局部读段。
   - **受影响**：编辑组 vs 对照组的全基因组比较（off-target、新增变异）。报告里"未见 off-target、
     编辑组未见新增变异"这类组间结论，读法都是"与编辑共分离"。
   - **影响最大**：客户以后拿编辑克隆和对照克隆比表型时，看到的差异可能来自 chr12p，而不是 `PPP1R2`。
