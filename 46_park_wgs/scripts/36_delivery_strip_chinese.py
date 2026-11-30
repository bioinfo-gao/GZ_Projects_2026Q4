"""P46 —— 交付目录去中文（user directive 2026-11-30：最终交付目录不应该有中文文件）。

覆盖面比 34_stage5_translate_delivered_tables.py 大：34_ 只处理 2 个文件、且路径硬编码到 1126 目录,
其译文事后又被 33_build_delivery.sh 用未翻译的副本覆盖（1126/1127/1130 实测中文仍在）。
本脚本取代它：对整个交付目录做一次去中文,结束时断言【全目录】0 个 CJK 字符。

译文沿用 34_ 已定的措辞（同一批判定列,不另起一套说法）。

顺带去掉两处不该出现在客户交付物里的内部痕迹：
  · `阳性对照（P31 两个共有接头）` —— P31 是另一个客户项目的编号,不得出现在本客户的交付物里
  · `见 plan §10.11⑫` —— 指向内部计划文档,客户手上没有那份文件

例外（不动,且必须说明理由）：
  · qc/*.html 里的 CJK 来自 MultiQC 自带的 JavaScript 日期本地化正则（`闰?十?[一二三四五六七八九]?月`），
    属第三方导出内容 —— 规则是软件自带导出原样保留。

用法：python3 36_delivery_strip_chinese.py 20261130
"""
import csv, json, os, re, sys

CJK = re.compile(r"[一-鿿　-〿！-～]")
# --check-only：只跑末尾的全目录扫描,不改任何文件（供 35_cut_delivery_date.sh 当断言用）
args = [a for a in sys.argv[1:] if a != "--check-only"]
CHECK_ONLY = "--check-only" in sys.argv[1:]
YMD = args[0] if args else sys.exit("用法: 36_delivery_strip_chinese.py [--check-only] YYYYMMDD")
P = "/home/gao/projects_2026Q4/46_park_wgs"
DEL = f"{P}/custom_research_report_{YMD}"
# MultiQC 自带导出：第三方 JS 里的中文月份正则,不是我们写入的内容
THIRD_PARTY = {"qc/MultiQC_report.html", "qc/multiqc/P46_stage0_multiqc.html"}

S6 = "not determinable: target-locus contamination (see report Section 7.1)"

# 整值精确替换（译文沿用 34_）
VALUES = {
    # ---- on_target 判定列 ----
    "WT（两切点均有干净跨越读段）": "WT (clean spanning reads at both cut sites)",
    "n/a（无 Δ202 等位）": "n/a (no 202-bp deletion allele)",
    "亦为 Δ202 或亦丢失": "also carries the 202-bp deletion, or is lost",
    "切点小 indel @ CUT1": "small indel at cut 1",
    "与杂合一致": "clonal; deletion on one of two copies",
    "亚克隆（Δ202 占比 29% << 50%，克隆不纯）":
        "sub-clonal (deletion in ~29% of cells; 50% expected for a pure clone)",
    "亚克隆（Δ202 占比 32% << 50%，克隆不纯）":
        "sub-clonal (deletion in ~32% of cells; 50% expected for a pure clone)",
    "亚克隆（Δ202 占比 0% << 50%，克隆不纯）":
        "sub-clonal (deletion in ~0% of cells; 50% expected for a pure clone)",
    "双等位/纯合样": "consistent with both copies edited",
    "WT（无 Δ202 证据）": "no deletion",
    "单等位 Δ202（另一等位 WT）": "single-allele 202-bp deletion (other allele WT)",
    "双等位 Δ202": "both alleles carry the 202-bp deletion",
    "双等位编辑：一条 Δ202 + 一条切点 indel(CUT1)":
        "both alleles edited: one 202-bp deletion + one small indel at cut 1",
    "深度在缺失区【反而升高】(d_norm=3.26)，不可按缺失解读，需专门查":
        "depth is higher, not lower, across the deleted interval (d_norm = 3.26); "
        "this cannot be read as a deletion and needs dedicated checking",
    "靶点窗口读段 19,620（其余样本 982–1,290）、d_norm=3.26（缺失区深度反而升高）⇒ "
    "amplicon 样污染，基因型不可按表面值判读":
        "19,620 reads in the target window (982-1,290 in every other clone) and d_norm = 3.26 "
        "(depth higher, not lower, across the deleted interval): amplicon-like contamination, "
        "so the genotype cannot be read at face value",
    # ---- filter_impact_audit.why ----
    "窗口 chr3:195539947-195546149 内全部 SAM 记录":
        "all SAM records within the window chr3:195,539,947-195,546,149",
    "FLAG 0x100；bwa-mem2 未给 -a 故应为 0，非 0 则需查比对参数":
        "FLAG 0x100 (secondary alignment); expected to be 0 because bwa-mem2 was run without -a, "
        "so a non-zero count would mean the alignment parameters need checking",
    "FLAG 0x400；PCR/光学重复，不是独立分子 ⇒ 计数时排除":
        "FLAG 0x400 (PCR or optical duplicate); not an independent molecule, so excluded from counts",
    "FLAG 0x800；不是独立分子，但是 split/chimeric 结构的直接证据 ⇒ 单独建表不丢弃":
        "FLAG 0x800 (supplementary alignment); not an independent molecule, but direct evidence of "
        "split/chimeric structure, so tabulated separately rather than discarded",
    "去重后参与断端/接头判定的记录":
        "records used for the break-end and junction calls after duplicate removal",
    "仅 primary，用于'连续跨过'与深度类判定":
        "primary alignments only; used for the spanning-read and depth-based calls",
    "起点<=cut-15 且终点>=cut+15 且 maxclip<20":
        "start <= cut-15 and end >= cut+15 and maximum soft clip < 20 bp",
    # ---- copy_number ----
    "chr7(对照臂)": "chr7 (reference arm)",
    # ---- vector/junction_fixedness_summary.json ----
    "阳性对照（P31 两个共有接头）":
        "positive control (two junctions known to be shared, from an earlier in-house dataset)",
    "10 样本共有（亲本背景）": "shared by all 10 clones (parental background)",
    "部分样本共有（2–9）": "shared by some clones (2-9)",
    "仅 1 个样本": "present in a single clone",
    "阳性对照层若以 fixed 为主、而『仅 1 个样本』层以 scattered 为主 ⇒ 判据可用，"
    "且单样本接头多为本底；treated_only_fixed 是唯一需要逐条判读的清单。":
        "If the positive-control layer is mostly fixed while the single-clone layer is mostly "
        "scattered, the criterion is working and junctions seen in only one clone are largely "
        "background; treated_only_fixed is the only list that needs to be read case by case.",
    # ---- variants ----
    "carrier==1 且其余 9 样本 GT=0/0 且 DP>=10":
        "carrier == 1 and the other 9 clones GT = 0/0 with DP >= 10",
    "chr12p 拷贝数两组不同（7 处理 4 拷贝 vs 3 对照 2 拷贝，见 plan §10.11⑫）⇒ "
    "组间差异混有谱系差异，结论只能表述为『与编辑共分离』，不得表述为因果。":
        "chr12p copy number differs between the groups (4 copies in the 7 edited clones against 2 "
        "in the 3 controls), so group differences carry a lineage component as well as an editing "
        "component; conclusions are therefore stated as segregating with the edit, not as caused "
        "by it.",
    "SV 仅 DELLY 单一方法（Manta 在本数据集不可行）⇒ 断点级结论按『候选』表述；"
    "且编辑组与对照组核型不同源（chr12p），组间差异只能表述为『与编辑共分离』。":
        "Structural variants were called with DELLY only (Manta was not viable on this dataset), "
        "so breakpoint-level results are reported as candidates; in addition the edited and control "
        "clones differ in karyotype (chr12p), so group differences are stated as segregating with "
        "the edit.",
}
# Sample_6 的三列不取表面值 —— 报告 §7.1/§8.1 判定其基因型不可判读（34_ 的既有决定）
S6_COLS = ("allele2_state", "clonality", "call")

changed = []


def conv(v):
    return VALUES[v] if isinstance(v, str) and v in VALUES else v


def do_tsv(rel, sample_col=None, s6=False):
    p = f"{DEL}/{rel}"
    rows = list(csv.DictReader(open(p, encoding="utf-8"), delimiter="\t"))
    cols = list(rows[0])
    n = 0
    for r in rows:
        for c in cols:
            if s6 and sample_col and r.get(sample_col) == "Sample_6" and c in S6_COLS:
                if r[c] != S6: r[c] = S6; n += 1
                continue
            new = conv(r[c])
            if new != r[c]: r[c] = new; n += 1
    for r in rows:
        for c in cols:
            if CJK.search(str(r[c])): sys.exit(f"FATAL 未覆盖的中文 {rel} [{c}]: {r[c]}")
    with open(p, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader(); w.writerows(rows)
    changed.append((rel, n))


def walk(o, s6_sample=False):
    if isinstance(o, dict):
        out = {}
        for k, v in o.items():
            nk = conv(k)
            if s6_sample and k == "Sample_6" and isinstance(v, dict):
                v = {kk: (S6 if kk in S6_COLS else vv) for kk, vv in v.items()}
            out[nk] = walk(v, s6_sample)
        return out
    if isinstance(o, list):
        return [walk(v, s6_sample) for v in o]
    return conv(o)


def do_json(rel, s6_sample=False):
    p = f"{DEL}/{rel}"
    before = open(p, encoding="utf-8").read()
    obj = walk(json.loads(before), s6_sample)
    txt = json.dumps(obj, indent=1, ensure_ascii=False) + "\n"
    if CJK.search(txt): sys.exit(f"FATAL 未覆盖的中文 {rel}: {CJK.findall(txt)[:5]}")
    open(p, "w", encoding="utf-8").write(txt)
    changed.append((rel, 0 if txt == before else 1))


if not CHECK_ONLY:
    do_tsv("on_target/ontarget_summary.tsv", sample_col="sample", s6=True)
    do_tsv("on_target/calibration_vs_client_corrected.tsv")
    do_tsv("on_target/filter_impact_audit.tsv")
    do_tsv("copy_number/chr12p_baf_crosscheck.tsv")
    do_json("on_target/ontarget_summary.json", s6_sample=True)
    do_json("copy_number/verdict.json")
    do_json("vector/junction_fixedness_summary.json")
    do_json("variants/stage4d_summary.json")
    do_json("variants/private_sv_summary.json")

for rel, n in changed:
    print(f"  {rel}: {n} 处替换")

# ── 全目录硬断言：除 MultiQC 自带 HTML 外,一个 CJK 字符都不许剩 ──
bad = []
for root, _, files in os.walk(DEL):
    for fn in files:
        p = os.path.join(root, fn)
        rel = os.path.relpath(p, DEL)
        if rel in THIRD_PARTY: continue
        try:
            txt = open(p, encoding="utf-8", errors="strict").read()
        except (UnicodeDecodeError, OSError):
            continue  # 二进制产物（bcf/vcf.gz/pdf/tbi）不含可读文本
        if CJK.search(txt):
            bad.append((rel, len(CJK.findall(txt))))
if bad:
    for rel, n in bad: print(f"  ✗ 仍有中文: {rel}（{n} 个字符）")
    sys.exit("STRIP_CHINESE_FAILED")
print(f"✓ 交付目录 0 个中文字符（MultiQC 自带 HTML {len(THIRD_PARTY)} 个按规则豁免）")
print(f"STRIP_CHINESE_OK  {DEL}")
