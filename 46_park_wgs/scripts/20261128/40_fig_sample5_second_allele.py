#!/usr/bin/env python3
"""P46 内部说明图：Sample_5 第二个 copy 到底是什么（Δ8 bp，不是 ~210 bp）。

三个 panel：
  A  两个 copy 的事件示意 + 被实测排除的「copy 2 缩短 ~210 bp」模型
  B  实测逐碱基深度（Sample_5 / Sample_7 双等位 Δ202 / Ctr_1 未编辑）
  C  CUT1 与 CUT2 的读段分类计数（clean spanning / Δ8-spanning / Δ202 junction）

数据来源（只读，不改）：
  depth   = samtools depth -a -Q 20，源 BAM 见 BAMDIR
  读段计数 = custom_research_report_20261127/on_target/ontarget_summary.tsv
             + indels_near_cutsites.tsv + junction_reads.tsv
配色：V21 十色系（select_palette），语义固定，panel 间一致。
"""
import csv
import sys
import subprocess
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Rectangle

# 中文字形：font.sans-serif 不做逐字形回退，必须写 font.family 列表
# （见 /home/gao/Utilities/software_pitfalls/matplotlib_cjk_font.md；缺字形只告警不报错）
_PREF = ("Noto Sans CJK SC", "Source Han Sans SC", "WenQuanYi Zen Hei", "Droid Sans Fallback")
_avail = {f.name for f in font_manager.fontManager.ttflist}
_cjk = next((n for n in _PREF if n in _avail), None)
if not _cjk:
    raise RuntimeError(f"本机无中文字体，图内中文会变方框；候选：{_PREF}")
matplotlib.rcParams["font.family"] = [_cjk, "DejaVu Sans"]

sys.path.insert(0, "/home/gao/Utilities/color_and_format/python/color_figures_with_preconfigured_sets")
from palette_priority import select_palette  # noqa: E402

P = Path("/home/gao/projects_2026Q4/46_park_wgs")
DEL = P / "custom_research_report_20261127/on_target"
BAMDIR = Path("/srv/external_data/gao_projects/46_park_wgs_bam/stage0_20261121/bam")
OUT = P / "Biology"
TMP = Path("/tmp/claude-1001/-home-gao/039fa763-1011-4f7e-9498-253936e16cb7/scratchpad")

# ── 坐标事实（junction.tsv + CIGAR，全部 1-based inclusive）────────────────
CUT1, CUT2 = 195542947, 195543149          # 脚本 11_stage1_ontarget.py 的切点定义
D202_LEFT_KEPT, D202_RIGHT_KEPT = 195542947, 195543150   # junction read 定出的两侧保留碱基
D8_FIRST, D8_LAST = 195542947, 195542954   # CIGAR: D 8 @ 195542947
WIN = (195542600, 195543500)
VIEW = (195542820, 195543290)              # 作图窗口
START_CODON = (195543023, 195543025)       # GENCODE v45 ENST00000618156.5，minus strand
EXON1 = (195542904, 195543325)
CDS1 = (195542904, 195543025)

# V21 取色顺序：Coral, Blue, Pure red, Teal, Gold, Sky blue, Purple pink, ...
# 语义固定且三个 panel 一致：
#   样本 = Sample_5 Coral / Sample_7 Blue / Ctr_1 Pure red
#   事件 = Δ202 Teal / Δ8 Gold / 无事件(clean, intact) Neutral
#   被排除的模型 = Purple pink（与任一样本色、事件色都不相交）
_V21 = select_palette(7)
COL = {"s5": _V21[0], "s7": _V21[1], "ctr": _V21[2],
       "d202": _V21[3], "d8": _V21[4], "wrong": _V21[6], "clean": "#8A8F98"}
NEUTRAL = "#8A8F98"


def depth(sample):
    f = TMP / f"depth_{sample}.txt"
    if not f.exists():
        bam = BAMDIR / f"{sample}.markdup.bam"
        with open(f, "w") as fh:
            subprocess.run(["conda", "run", "-n", "regular_bioinfo", "samtools", "depth",
                            "-a", "-Q", "20", "-r", f"chr3:{WIN[0]}-{WIN[1]}", str(bam)],
                           stdout=fh, check=True)
    d = {}
    for line in open(f):
        _, pos, v = line.split()
        d[int(pos)] = int(v)
    assert len(d) == WIN[1] - WIN[0] + 1, f"{sample} 深度行数不符：{len(d)}"
    return d


def read_counts():
    row = next(r for r in csv.DictReader(open(DEL / "ontarget_summary.tsv"), delimiter="\t")
               if r["sample"] == "Sample_5")
    d8 = {r["read"] for r in csv.DictReader(open(DEL / "indels_near_cutsites.tsv"), delimiter="\t")
          if r["sample"] == "Sample_5" and r["cut"] == "CUT1"}
    jr = {r["read"] for r in csv.DictReader(open(DEL / "junction_reads.tsv"), delimiter="\t")
          if r["sample"] == "Sample_5"}
    assert not (d8 & jr), "Δ8 与 Δ202 读段集合相交 —— 两事件本应互斥"
    return row, len(d8), len(jr)


summary, n_d8_reads, n_jr = read_counts()
dep = {s: depth(s) for s in ("Sample_5", "Sample_7", "Ctr_1")}

fig = plt.figure(figsize=(7.4, 8.2))
gs = fig.add_gridspec(3, 1, height_ratios=[0.80, 1.10, 0.82], hspace=0.44,
                      left=0.115, right=0.70, top=0.955, bottom=0.075)

# ══ Panel A：两个 copy 的事件示意 ═══════════════════════════════════════════
axA = fig.add_subplot(gs[0])
axA.set_xlim(*VIEW)
axA.set_ylim(0.18, 4.55)
axA.axis("off")
axA.set_title("A  Sample_5 的两个 copy：两个不同事件，各占一个 copy",
              loc="left", fontsize=9.5, fontweight="bold")

# 参考轨道：exon 1 / CDS / start codon
y = 3.55
axA.add_patch(Rectangle((max(EXON1[0], VIEW[0]), y - 0.10),
                        min(EXON1[1], VIEW[1]) - max(EXON1[0], VIEW[0]), 0.20,
                        facecolor="#D9DCE1", edgecolor="none"))
axA.add_patch(Rectangle((max(CDS1[0], VIEW[0]), y - 0.16),
                        min(CDS1[1], VIEW[1]) - max(CDS1[0], VIEW[0]), 0.32,
                        facecolor=NEUTRAL, edgecolor="none"))
axA.add_patch(Rectangle((START_CODON[0] - 6, y - 0.26), 14, 0.52,
                        facecolor="#3C4147", edgecolor="black", lw=0.5))
axA.text(START_CODON[0] + 16, y + 0.02, "ATG (start codon)", fontsize=7.4, va="center")
axA.text(VIEW[0], y + 0.72, "PPP1R2  exon 1 / CDS（minus strand，转录方向 →）",
         fontsize=7.6, va="bottom")
axA.annotate("", xy=(195542870, y + 0.70), xytext=(195542990, y + 0.70),
             arrowprops=dict(arrowstyle="->", lw=0.9, color="black"))

for cut, lab in ((CUT1, "CUT1"), (CUT2, "CUT2")):
    axA.plot([cut, cut], [0.25, 4.02], color="black", lw=0.8, ls=(0, (3, 2)), zorder=1)
    axA.text(cut, 4.08, lab, fontsize=7.4, ha="center")

def allele(y, label, kept, color, note, hatch=None, alpha=1.0):
    """kept = [(start, end), ...] 该 copy 上保留的区段；其余为缺失。"""
    for a, b in kept:
        a, b = max(a, VIEW[0]), min(b, VIEW[1])
        if b > a:
            axA.add_patch(Rectangle((a, y - 0.15), b - a, 0.30, facecolor=color,
                                    edgecolor="black", lw=0.4, alpha=alpha, hatch=hatch))
    axA.text(VIEW[0] - 8, y, label, fontsize=8, ha="right", va="center")
    axA.text(VIEW[1] + 6, y, note, fontsize=7.4, va="center")

# copy 1：Δ202（junction read 定长）
allele(2.75, "copy 1", [(VIEW[0], D202_LEFT_KEPT), (D202_RIGHT_KEPT, VIEW[1])],
       COL["d202"], "Δ202 bp\n（跨 CUT1–CUT2）")
axA.plot([D202_LEFT_KEPT, D202_RIGHT_KEPT], [2.75, 2.75], color=COL["d202"], lw=0.9,
         ls=(0, (2, 2)))
# copy 2：Δ8（CIGAR D8，无 microhomology ⇒ 表示唯一）
allele(1.70, "copy 2", [(VIEW[0], D8_FIRST - 1), (D8_LAST + 1, VIEW[1])],
       COL["d8"], "Δ8 bp\n（只在 CUT1）")
axA.annotate("Δ8 bp：此窗口宽 470 bp，8 bp 仅约 2 像素；\n实际缺口见 panel B 的零深度窗",
             xy=(D8_FIRST + 3, 1.52), xytext=(195543010, 1.18),
             fontsize=7.0, va="top", ha="center",
             arrowprops=dict(arrowstyle="->", lw=0.8, color="black"))
# 被排除的模型
allele(0.50, "被排除", [(VIEW[0], D202_LEFT_KEPT), (D202_RIGHT_KEPT, VIEW[1])],
       COL["wrong"], "「copy 2 也缩短 ~210 bp」\n⇒ 与 panel B 实测矛盾",
       hatch="///", alpha=0.45)
axA.text(VIEW[0] - 8, 0.24, "的模型", fontsize=8, ha="right", va="center")
axA.text((D202_LEFT_KEPT + D202_RIGHT_KEPT) / 2, 0.50, "✗", fontsize=15, ha="center",
         va="center", color=COL["wrong"], fontweight="bold")

# ══ Panel B：实测逐碱基深度 ════════════════════════════════════════════════
axB = fig.add_subplot(gs[1])
axB.set_title("B  实测逐碱基深度（samtools depth -Q 20）：Δ202 区间内 copy 2 仍保留 195/202 bp",
              loc="left", fontsize=9.5, fontweight="bold")
xs = list(range(VIEW[0], VIEW[1] + 1))
for s, key, lw in (("Ctr_1", "ctr", 1.0), ("Sample_7", "s7", 1.0), ("Sample_5", "s5", 1.5)):
    axB.plot(xs, [dep[s][x] for x in xs], color=COL[key], lw=lw,
             label={"Ctr_1": "Ctr_1（未编辑）",
                    "Sample_7": "Sample_7（两个 copy 均 Δ202）",
                    "Sample_5": "Sample_5"}[s])
axB.axvspan(D202_LEFT_KEPT + 1, D202_RIGHT_KEPT - 1, color=COL["d202"], alpha=0.10, zorder=0)
axB.axvspan(D8_FIRST, D8_LAST, color=COL["d8"], alpha=0.35, zorder=0)
for cut in (CUT1, CUT2):
    axB.axvline(cut, color="black", lw=0.7, ls=(0, (3, 2)), zorder=1)
axB.set_ylabel("depth (reads)", fontsize=8.5)
axB.set_xlabel("chr3 坐标 (GRCh38)", fontsize=8.5)
axB.set_ylim(0, 78)
axB.tick_params(labelsize=7.6)
axB.legend(loc="upper left", bbox_to_anchor=(1.02, 1.0), fontsize=7.4,
           frameon=False, handlelength=1.6)
axB.ticklabel_format(axis="x", style="plain", useOffset=False)
axB.set_xticks([195542850, 195542950, 195543050, 195543150, 195543250])
axB.set_xticklabels(["195,542,850", "195,542,950", "195,543,050", "195,543,150", "195,543,250"])
axB.annotate("7 bp 零深度（948–954）\n两个 copy 都缺这一段",
             xy=(D8_LAST, 1.5), xytext=(195542826, 15.5), fontsize=7.2, ha="left",
             arrowprops=dict(arrowstyle="->", lw=0.8, color="black"))
axB.annotate("半深度平台 ≈ 24×：这 195 bp 只来自 copy 2",
             xy=(195543070, 20.5), xytext=(195543090, 7), fontsize=7.2, ha="center",
             arrowprops=dict(arrowstyle="->", lw=0.8, color="black"))

# ══ Panel C：读段分类计数 ══════════════════════════════════════════════════
axC = fig.add_subplot(gs[2])
axC.set_title("C  跨切点读段的分类计数（Sample_5）", loc="left",
              fontsize=9.5, fontweight="bold")
# Δ8 一栏取 cross_indel_CUT*（跨切点 ±15 bp 且 maxclip 合格的读段），与报告 §7.1 同一口径；
# 另有 13 条读段的 CIGAR 带该 Δ8 但不满足跨越条件，不混入此栏（见文档「口径」一节）。
cats = [("clean spanning\n（两侧连续、无 indel）", "clean",
         int(summary["cross_clean_CUT1"]), int(summary["cross_clean_CUT2"])),
        ("Δ8 bp spanning", "d8",
         int(summary["cross_indel_CUT1"]), int(summary["cross_indel_CUT2"])),
        ("Δ202 junction reads\n（同时跨两个断点）", "d202", n_jr, n_jr)]
w = 0.26
for i, (lab, key, v1, v2) in enumerate(cats):
    for j, v in enumerate((v1, v2)):
        axC.bar(j + (i - 1) * w, v, width=w, color=COL[key], edgecolor="black", lw=0.4,
                label=lab if j == 0 else None)
        axC.text(j + (i - 1) * w, v + 0.6, str(v), ha="center", fontsize=7.4)
axC.set_xticks([0, 1])
axC.set_xticklabels(["CUT1 (195,542,947)", "CUT2 (195,543,149)"], fontsize=8)
axC.set_ylabel("reads", fontsize=8.5)
axC.set_ylim(0, 22)
axC.tick_params(labelsize=7.6)
axC.legend(loc="upper left", bbox_to_anchor=(1.02, 1.0), fontsize=7.4, frameon=False)
axC.text(-0.44, 21.5, "CUT1 无任何 clean read ⇒ 两个 copy 都在 CUT1 被切\n"
         "CUT2 有 13 条 clean read ⇒ copy 2 在 CUT2 完整",
         fontsize=7.2, ha="left", va="top")

# ── 断言：颜色语义不撞、画出的点数/数字与源表一致 ──────────────────────────
assert len(set(COL.values())) == len(COL), "语义色撞色：%s" % COL
_d202 = set(range(D202_LEFT_KEPT + 1, D202_RIGHT_KEPT))
_d8 = set(range(D8_FIRST, D8_LAST + 1))
assert len(_d202) == 202 and len(_d8) == 8
assert len(_d202 & _d8) == 7, "两事件重叠段应为 7 bp（零深度窗）"
assert len(_d202 - _d8) == 195, "copy 2 在 Δ202 区间内保留应为 195 bp"
assert all(dep["Sample_5"][p] <= 1 for p in sorted(_d202 & _d8)), "零深度窗与实测不符"
assert int(summary["cross_clean_CUT1"]) == 0 and int(summary["cross_clean_CUT2"]) == 13
assert n_d8_reads == 13 and n_jr == 13, (n_d8_reads, n_jr)
assert dep["Sample_5"][D8_FIRST + 1] == 0 and dep["Sample_7"][195543050] == 0

OUT.mkdir(exist_ok=True)
for ext in ("pdf", "png"):
    fig.savefig(OUT / f"Sample_5_second_allele_1128.{ext}", dpi=300)
print("写出：", OUT / "Sample_5_second_allele_1128.pdf", "+ .png")
print("读段计数 CUT1 clean/Δ8/Δ202 =", summary["cross_clean_CUT1"], n_d8_reads, n_jr)
