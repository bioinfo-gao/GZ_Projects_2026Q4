#!/usr/bin/env python3
"""P46 内部说明图：chr12p 在 7 个编辑克隆为 4 拷贝、3 个对照为 2 拷贝。

回答三个被问到的问题，一个 panel 一个：
  A  是整条 chr12 还是只有短臂？ → 10 kb bin 的 log2 深度比沿 chr12 全长，台阶正好在着丝粒；
     同时标出 12p 内唯一的例外区间（chr12:24.30-25.97 Mb，对照组在此为 3 拷贝而非 2）
  B  凭什么说是 4 个拷贝而不是别的数？ → 杂合位点 B 等位比例（BAF），不依赖任何深度基线
  C  "四倍体" 还是 "一条臂 4 个拷贝"？ → 示意：基因组整体 diploid，只有 12p 多出两份

数据来源（只读，不改）：
  depth  = analysis/stage4c_cnv_20261123/tables/cnv_logratio_10kb.rds
           （$LR = 相对十克隆逐 bin median 的 log2 比值；$W = bin 索引 + 各样本归一化深度）
  BAF    = custom_research_report_20261127/copy_number/chr12p_baf_crosscheck.tsv
  分段   = custom_research_report_20261127/copy_number/cnv_segments_n10.tsv（DNAcopy，独立于本脚本）
配色：V21 十色系（select_palette），语义固定且三个 panel 一致。
图内文字一律英文（2026-11-28 起的硬规则），脚本末尾有断言强制。
"""
import csv
import statistics as st
import subprocess
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

sys.path.insert(0, "/home/gao/Utilities/color_and_format/python/color_figures_with_preconfigured_sets")
from palette_priority import select_palette  # noqa: E402

P = Path("/home/gao/projects_2026Q4/46_park_wgs")
RDS = P / "analysis/stage4c_cnv_20261123/tables/cnv_logratio_10kb.rds"
BAF = P / "custom_research_report_20261127/copy_number/chr12p_baf_crosscheck.tsv"
SEG = P / "custom_research_report_20261127/copy_number/cnv_segments_n10.tsv"
OUT = P / "Biology"
TMP = Path("/tmp/claude-1001/-home-gao/039fa763-1011-4f7e-9498-253936e16cb7/scratchpad")
CHR12_TSV = TMP / "chr12_logratio_10kb.tsv"

CONTROLS = ["Ctr_1", "Ctr_2", "Ctr_3"]
EDITED = [f"Sample_{i}" for i in range(1, 8)]
# Sample_6 文库重复率 34.7%、bin MAD 0.095（十克隆最高），逐 bin 噪声显著大于其余九个，
# 故 panel A 用虚线单独画，不混进 edited 的实线束；臂级中位也不计入它。
NOISY = "Sample_6"
EDITED_CLEAN = [s for s in EDITED if s != NOISY]

# ── 坐标事实（GRCh38）────────────────────────────────────────────────────────
CHR12_LEN = 133_275_309
CEN_START, CEN_END = 34_769_694, 37_185_252   # UCSC centromere 注释区间
PQ_SPLIT = 35_500_000                          # 分臂阈值，与 21_chr12p_baf_crosscheck.py:15 一致
# 12p 内的例外区间：边界取三个对照 DNAcopy 片段的并集（Ctr_1/Ctr_3 止于 25,970,000，
# Ctr_2 止于 25,980,000，差一个 10 kb bin，即分段的分辨率下限）
EXC = (24_300_000, 25_980_000)
SMOOTH = 51                                    # 滑动中位窗口（bin），51 × 10 kb = 510 kb

# ── 配色：语义固定，三个 panel 一致 ─────────────────────────────────────────
_V21 = select_palette(4)                       # Coral, Blue, Pure red, Teal
COL = {
    "edited": _V21[0],      # Coral     —— 编辑克隆（Sample_6 除外）
    "control": _V21[1],     # Blue      —— 对照克隆
    "noisy": _V21[2],       # Pure red  —— Sample_6
    "exc": _V21[3],         # Teal      —— 12p 内的例外区间（3 拷贝）
    "cen": "#D8DBDF",       # 着丝粒带：中性灰，与任一语义色不相交
    "ref": "#3C4147",       # 参考线 / 正文：深中性灰
    "panel_bg": "#F2F4F6",  # panel C 的分组底色
}


# ── 数据读取 ────────────────────────────────────────────────────────────────
def extract_chr12():
    """用 Rscript 把 RDS 里 chr12 的 10 kb bin log2 比值抽成 TSV（缺则生成）。"""
    if CHR12_TSV.exists():
        return
    TMP.mkdir(parents=True, exist_ok=True)
    r = f'''
x <- readRDS("{RDS}")
W <- as.data.frame(x$W); LR <- x$LR
i <- which(W$chr == "chr12")
d <- data.frame(chr = "chr12", b = W$b[i], pos = (W$b[i] - 0.5) * 10000)
d <- cbind(d, round(LR[i, , drop = FALSE], 4))
write.table(d, "{CHR12_TSV}", sep = "\\t", quote = FALSE, row.names = FALSE)
'''
    subprocess.run(["conda", "run", "-n", "regular_bioinfo", "Rscript", "-e", r],
                   check=True, capture_output=True)


def load_chr12():
    rows = list(csv.DictReader(CHR12_TSV.open(), delimiter="\t"))
    pos = [float(r["pos"]) for r in rows]
    lr = {s: [float(r[s]) if r[s] not in ("NA", "NaN", "") else None for r in rows]
          for s in CONTROLS + EDITED}
    return pos, lr


def roll_median(v, w):
    """滑动中位；有效点不足半窗的位置返回 None（不插值、不外推）。"""
    h, out = w // 2, []
    for i in range(len(v)):
        seg = [x for x in v[max(0, i - h):i + h + 1] if x is not None]
        out.append(st.median(seg) if len(seg) >= w // 2 else None)
    return out


def arm_median(v, pos, lo, hi, excl=None):
    s = [x for x, p in zip(v, pos) if x is not None and lo <= p < hi
         and not (excl and excl[0] <= p < excl[1])]
    return st.median(s) if s else float("nan")


def load_baf():
    out = {}
    for r in csv.DictReader(BAF.open(), delimiter="\t"):
        out.setdefault(r["arm"], {})[r["sample"]] = float(r["median_baf"])
    return out


extract_chr12()
POS, LR = load_chr12()
BAFD = load_baf()

# 臂级中位（标注里的数字全部由此计算，不手写）。12p 一律排除例外区间。
P_CTR = st.median([arm_median(LR[s], POS, 0, CEN_START, excl=EXC) for s in CONTROLS])
P_ED = st.median([arm_median(LR[s], POS, 0, CEN_START, excl=EXC) for s in EDITED_CLEAN])
Q_CTR = st.median([arm_median(LR[s], POS, CEN_END, 1e9) for s in CONTROLS])
Q_ED = st.median([arm_median(LR[s], POS, CEN_END, 1e9) for s in EDITED_CLEAN])
E_CTR = st.median([arm_median(LR[s], POS, *EXC) for s in CONTROLS])
P_DIFF, Q_DIFF, E_DIFF = P_CTR - P_ED, Q_CTR - Q_ED, E_CTR - P_ED

# 台阶定位：对照组逐 bin 中位的滑动中位，从 < -0.6 档跨到 > -0.3 档（仅在例外区间之后搜索）
CTR_TRACK = roll_median(
    [st.median([LR[s][i] for s in CONTROLS if LR[s][i] is not None])
     if any(LR[s][i] is not None for s in CONTROLS) else None for i in range(len(POS))],
    SMOOTH)
_last_low = _first_high = None
for i, m in enumerate(CTR_TRACK):
    if m is None or POS[i] < EXC[1]:
        continue
    if m < -0.6:
        _last_low = POS[i]
    elif m > -0.3 and _last_low is not None and _first_high is None:
        _first_high = POS[i]
BP_LO, BP_HI = _last_low, _first_high

# ── 作图 ────────────────────────────────────────────────────────────────────
fig = plt.figure(figsize=(11.6, 11.4))
gs = fig.add_gridspec(3, 1, height_ratios=[1.22, 1.00, 0.86], hspace=0.60,
                      left=0.085, right=0.785, top=0.950, bottom=0.068)

# ---- Panel A: log2 depth ratio along chromosome 12 -------------------------
axA = fig.add_subplot(gs[0])
YLO, YHI = -1.42, 0.78
axA.add_patch(Rectangle((CEN_START / 1e6, YLO), (CEN_END - CEN_START) / 1e6, YHI - YLO,
                        facecolor=COL["cen"], edgecolor="none", zorder=0))
axA.add_patch(Rectangle((EXC[0] / 1e6, YLO), (EXC[1] - EXC[0]) / 1e6, YHI - YLO,
                        facecolor=COL["exc"], alpha=0.16, edgecolor="none", zorder=0))

xm = [p / 1e6 for p in POS]


def draw(sample, color, ls="-", lw=1.1):
    y = roll_median(LR[sample], SMOOTH)
    axA.plot([x for x, v in zip(xm, y) if v is not None],
             [v for v in y if v is not None], color=color, lw=lw, ls=ls, alpha=0.9, zorder=2)


for s in EDITED_CLEAN:
    draw(s, COL["edited"])
draw(NOISY, COL["noisy"], ls=(0, (4, 2)))
for s in CONTROLS:
    draw(s, COL["control"], lw=1.3)

for yv, lab in ((0.0, "4 copies"), (-0.415, "3 copies"), (-1.0, "2 copies")):
    axA.axhline(yv, color=COL["ref"], lw=0.7, ls=":", zorder=1)
    axA.text(133.0, yv, f"  {lab}", ha="left", va="center", fontsize=8, color=COL["ref"],
             clip_on=False)
# 两组之间的差距：箭头放在 x = 8 Mb（该处无例外区间、无标注）
axA.annotate("", xy=(8, P_ED), xytext=(8, P_CTR),
             arrowprops=dict(arrowstyle="<->", color=COL["ref"], lw=1.1, shrinkA=0, shrinkB=0))
axA.text(45, -0.50,
         f"chr12p  controls lie {abs(P_DIFF):.3f} below the edited clones\n"
         f"             = depth ratio {2 ** P_DIFF:.3f}   (2 vs 4 copies predicts 0.500)\n"
         f"chr12q  difference {Q_DIFF:+.3f}   = ratio {2 ** Q_DIFF:.3f}   (the two groups agree)",
         ha="left", va="top", fontsize=8.5, color=COL["ref"], linespacing=1.6, family="monospace")

# 台阶位置
axA.annotate(f"step at {BP_LO / 1e6:.2f}-{BP_HI / 1e6:.2f} Mb,\n"
             f"centromere starts {CEN_START / 1e6:.2f} Mb",
             xy=(BP_HI / 1e6, -1.00), xytext=(43, -1.26), ha="left", va="center",
             fontsize=8, color=COL["ref"], linespacing=1.4,
             arrowprops=dict(arrowstyle="->", color=COL["ref"], lw=0.9,
                             connectionstyle="arc3,rad=-0.12"))
# 例外区间
axA.annotate(f"chr12:{EXC[0] / 1e6:.2f}-{EXC[1] / 1e6:.2f} Mb\n"
             f"controls sit at 3 copies here,\nnot 2 (KRAS, BCAT1, SOX5)",
             xy=((EXC[0] + EXC[1]) / 2e6, E_CTR), xytext=(4.5, 0.63),
             ha="left", va="top", fontsize=8, color=COL["ref"], linespacing=1.4,
             arrowprops=dict(arrowstyle="->", color=COL["ref"], lw=0.9,
                             connectionstyle="arc3,rad=0.22"))

axA.set_xlim(0, 133.5)
axA.set_ylim(YLO, YHI)
axA.set_xticks(range(0, 140, 20))
axA.set_xticklabels([str(v) for v in range(0, 140, 20)])
axA.set_xlabel("Position on chromosome 12 (Mb, GRCh38)")
axA.set_ylabel("log2 depth ratio\nvs ten-clone median")
axA.set_title("A   The difference spans the short arm and stops exactly at the centromere",
              loc="left", fontsize=10.5, fontweight="bold", pad=9)
axA.text(CEN_START / 2e6, YHI - 0.04, "chr12p", ha="center", va="top", fontsize=9.5,
         color=COL["ref"], fontweight="bold")
axA.text((CEN_END / 1e6 + 133.5) / 2, YHI - 0.04, "chr12q", ha="center", va="top",
         fontsize=9.5, color=COL["ref"], fontweight="bold")
axA.text((CEN_START + CEN_END) / 2e6, YLO + 0.05, "centromere", ha="center", va="bottom",
         fontsize=7, color=COL["ref"], rotation=90)

# ---- Panel B: B-allele fraction by arm ------------------------------------
axB = fig.add_subplot(gs[1])
ARMS = ["chr12p", "chr12q", "chr7(对照臂)"]
ARM_LABEL = {"chr12p": "chr12p", "chr12q": "chr12q", "chr7(对照臂)": "chr7\n(reference arm)"}
for j, arm in enumerate(ARMS):
    for k, s in enumerate(CONTROLS):
        axB.plot(j - 0.26 + k * 0.058, BAFD[arm][s], "o", ms=7.5, color=COL["control"],
                 mec="white", mew=0.8, zorder=3)
    for k, s in enumerate(EDITED):
        axB.plot(j + 0.02 + k * 0.047, BAFD[arm][s], "s", ms=6.8,
                 color=COL["noisy"] if s == NOISY else COL["edited"],
                 mec="white", mew=0.8, zorder=3)
for yv, lab in ((0.500, "1:1  =  2 copies"), (0.333, "2:1  =  3 copies"),
                (0.250, "3:1  =  4 copies")):
    axB.axhline(yv, color=COL["ref"], lw=0.7, ls=":", zorder=1)
    # 标签放在轴内的空白处（chr12q 与 chr7 两组之间），避免与轴外注记相撞
    axB.text(1.34, yv, lab, ha="left", va="bottom", fontsize=8, color=COL["ref"])
axB.set_xticks(range(len(ARMS)))
axB.set_xticklabels([ARM_LABEL[a] for a in ARMS])
axB.set_xlim(-0.48, 2.44)
axB.set_ylim(0.165, 0.565)
axB.set_ylabel("Median B-allele fraction\nat heterozygous sites")
axB.set_title("B   The absolute copy number comes from allele ratios, which use no depth baseline",
              loc="left", fontsize=10.5, fontweight="bold", pad=9)
axB.text(-0.42, 0.185,
         "Reference-allele bias puts the 1:1 level at about 0.43 rather than 0.50;\n"
         "the three reference lines are the nominal expectations.",
         ha="left", va="bottom", fontsize=7.5, color=COL["ref"], linespacing=1.4)

# ---- Panel C: what 'four copies of one arm' means -------------------------
axC = fig.add_subplot(gs[2])
axC.set_xlim(0, 10)
axC.set_ylim(0, 3.6)
axC.axis("off")


def chrom(ax, x, y, h_p, h_q, col, lw=1.0):
    """示意染色体：短臂高 h_p、长臂高 h_q，着丝粒在 y 处。h_q = 0 表示只有多出来的短臂材料。"""
    w = 0.26
    ax.add_patch(Rectangle((x - w / 2, y), w, h_p, facecolor=col, edgecolor=COL["ref"],
                           lw=lw, zorder=2))
    if h_q > 0:
        ax.add_patch(Rectangle((x - w / 2, y - h_q), w, h_q, facecolor="white",
                               edgecolor=COL["ref"], lw=lw, zorder=2))
    ax.plot([x - w / 2 - 0.04, x + w / 2 + 0.04], [y, y], color=COL["ref"], lw=1.4, zorder=3)


for x0, label, n_extra, col in (
        (2.05, "Control clone\n(Ctr_1, Ctr_2, Ctr_3)", 0, COL["control"]),
        (6.15, "Edited clone\n(Sample_1 ... Sample_7)", 2, COL["edited"])):
    axC.add_patch(Rectangle((x0 - 1.45, 1.12), 2.9 + 0.58 * n_extra, 2.18,
                            facecolor=COL["panel_bg"], edgecolor="none", zorder=0))
    for k in range(2):
        chrom(axC, x0 - 0.40 + k * 0.80, 2.08, 0.74, 0.86, col)
    for k in range(n_extra):
        chrom(axC, x0 + 0.85 + k * 0.58, 2.08, 0.74, 0.0, col)
    axC.text(x0 + 0.29 * n_extra, 3.40, f"chr12p: {2 + n_extra} copies", ha="center",
             va="center", fontsize=9.5, color=COL["ref"], fontweight="bold")
    axC.text(x0 + 0.29 * n_extra, 1.04, label, ha="center", va="top", fontsize=9,
             color=COL["ref"], linespacing=1.35)

axC.text(9.9, 2.45, "Short arm (12p)", ha="right", va="center", fontsize=8, color=COL["ref"])
axC.text(9.9, 1.62, "Long arm (12q): 2 copies\nin all ten clones", ha="right", va="center",
         fontsize=8, color=COL["ref"], linespacing=1.35)
axC.set_title("C   'Four copies of chr12p' is an arm-level gain, not a tetraploid genome",
              loc="left", fontsize=10.5, fontweight="bold", pad=9)

# ---- legend and notes, outside every axes ---------------------------------
handles = [Line2D([], [], color=COL["control"], lw=1.6, marker="o", ms=7, mec="white",
                  label="Controls (n = 3)"),
           Line2D([], [], color=COL["edited"], lw=1.6, marker="s", ms=6.5, mec="white",
                  label="Edited clones (n = 6)"),
           Line2D([], [], color=COL["noisy"], lw=1.4, ls=(0, (4, 2)), marker="s", ms=6.5,
                  mec="white", label="Sample_6 (contaminated,\nhighest bin-level noise)")]
# 两条色带（着丝粒灰、例外区间青绿）不进图例：它们在 panel A 内各自带标注，
# 放进图例会与轴右侧的 "N copies" 刻度标签撞在一起。
fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.795, 0.945), frameon=False,
           fontsize=8.5, labelspacing=1.05, handlelength=2.3)
fig.text(0.795, 0.585,
         f"Panel A: one line per clone,\n{SMOOTH}-bin ({SMOOTH * 10} kb) rolling\n"
         "median of 10 kb bins; no\nbins excluded.\n\n"
         "Panel B: one point per clone\nper arm; all ten clones are\nshown in every arm.",
         ha="left", va="top", fontsize=8, color=COL["ref"], linespacing=1.5)

# panel C 的说明放在图级底部，避开 panel C 内的分组标签
fig.text(0.435, 0.008,
         "The rest of the genome is diploid (2n) in all ten clones. This is tetrasomy for 12p, "
         "an arm-level gain - not whole-genome tetraploidy.",
         ha="center", va="bottom", fontsize=8.5, color=COL["ref"], style="italic")

OUT.mkdir(parents=True, exist_ok=True)
fig.savefig(OUT / "chr12p_copy_number_1128.pdf")
fig.savefig(OUT / "chr12p_copy_number_1128.png", dpi=200)
plt.close(fig)

# ── 断言：出错必须报错，不靠看图发现 ────────────────────────────────────────
_sem = [COL["edited"], COL["control"], COL["noisy"], COL["exc"], COL["cen"],
        COL["ref"], COL["panel_bg"]]
assert len(set(_sem)) == len(_sem), f"panel 间语义色撞色：{_sem}"

_cjk = []
for ax in (axA, axB, axC):
    for t in (list(ax.texts) + [ax.title, ax.xaxis.label, ax.yaxis.label]
              + list(ax.get_xticklabels()) + list(ax.get_yticklabels())):
        if any("　" <= ch <= "鿿" for ch in t.get_text()):
            _cjk.append(t.get_text())
assert not _cjk, f"图内出现中文（本规则要求全英文）：{_cjk}"

assert 0.48 <= 2 ** P_DIFF <= 0.55, f"chr12p 深度比不在 2 vs 4 的区间：{2 ** P_DIFF:.3f}"
assert abs(2 ** Q_DIFF - 1.0) < 0.03, f"chr12q 两组深度不等，与「只有短臂」相悖：{2 ** Q_DIFF:.3f}"
assert -0.50 < E_DIFF < -0.30, f"例外区间对照组不在 3/4 档（log2 应约 -0.415）：{E_DIFF:.3f}"

_bp = BAFD["chr12p"]
assert all(0.40 <= _bp[s] <= 0.45 for s in CONTROLS), f"对照 chr12p BAF 偏离 2 拷贝：{_bp}"
assert all(0.22 <= _bp[s] <= 0.28 for s in EDITED), f"编辑 chr12p BAF 偏离 4 拷贝：{_bp}"
assert max(_bp[s] for s in EDITED) < min(_bp[s] for s in CONTROLS), "chr12p BAF 两组未分离"
for _arm in ("chr12q", "chr7(对照臂)"):
    _v = [BAFD[_arm][s] for s in CONTROLS + EDITED]
    assert max(_v) - min(_v) < 0.03, f"{_arm} 十克隆 BAF 不一致，不能当未受影响的对照臂：{_v}"

assert BP_LO is not None and BP_HI is not None, "未能定出 log2 比值的台阶位置"
assert BP_HI < PQ_SPLIT, f"台阶 {BP_HI:,.0f} 越过 p/q 分界 {PQ_SPLIT:,}"
assert abs(BP_LO - CEN_START) < 500_000, f"台阶 {BP_LO:,.0f} 距着丝粒起点超过 500 kb"

# DNAcopy 分段（独立方法）：对照组 chr12 不得有片段越过着丝粒；例外区间必须三个对照都被分出来
_seg_max, _exc_seen = {}, {}
for r in csv.DictReader(SEG.open(), delimiter="\t"):
    if r["chrom"] != "chr12" or r["ID"] not in CONTROLS:
        continue
    # ⚠ 该表由 R write.table 生成，整十万的坐标被写成 7e+05 / 1e+06（321 行中 8 行），
    #   直接 int() 会 ValueError ⇒ 一律先 float 再取整。
    _seg_max[r["ID"]] = max(_seg_max.get(r["ID"], 0), int(float(r["loc.end"])))
    # 用重叠比例而非包含关系：片段边界只到 10 kb bin，严格包含会把差一个 bin 的真片段判掉
    _s, _e = int(float(r["loc.start"])), int(float(r["loc.end"]))
    _ov = max(0, min(_e, EXC[1]) - max(_s, EXC[0]))
    if float(r["seg.mean"]) > -0.6 and _ov >= 0.8 * (_e - _s):
        _exc_seen.setdefault(r["ID"], []).append(float(r["seg.mean"]))
assert set(_seg_max) == set(CONTROLS), f"对照组 chr12 片段缺失：{_seg_max}"
assert max(_seg_max.values()) < CEN_END, f"对照组 chr12 片段越过着丝粒终点：{_seg_max}"
assert set(_exc_seen) == set(CONTROLS), f"例外区间未在三个对照中都被分段检出：{_exc_seen}"

print(f"chr12p (excl. exception)  control {P_CTR:+.3f} | edited {P_ED:+.3f} | "
      f"gap {P_DIFF:+.3f} -> ratio {2 ** P_DIFF:.3f}")
print(f"chr12q                    control {Q_CTR:+.3f} | edited {Q_ED:+.3f} | "
      f"gap {Q_DIFF:+.3f} -> ratio {2 ** Q_DIFF:.3f}")
print(f"exception {EXC[0]:,}-{EXC[1]:,}  control {E_CTR:+.3f} vs edited 12p {P_ED:+.3f} "
      f"-> {E_DIFF:+.3f} (3/4 predicts -0.415)")
print(f"step located in {BP_LO:,.0f} - {BP_HI:,.0f}  (centromere starts {CEN_START:,})")
print("DNAcopy exception seg.mean per control: " +
      ", ".join(f"{k}={'/'.join(f'{v:.3f}' for v in vs)}" for k, vs in sorted(_exc_seen.items())))
print(f"wrote {OUT / 'chr12p_copy_number_1128.pdf'}")
