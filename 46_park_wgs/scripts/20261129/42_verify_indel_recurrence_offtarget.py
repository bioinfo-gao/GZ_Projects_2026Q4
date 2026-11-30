#!/usr/bin/env python3
"""
核验交付报告 §3 第 2 条 / §7.x / §330 行结论表引用的那句承重断言：

    "Read-level inspection of the 7 edited-only sites found no instance of the
     same indel recurring in more than one clone"

为什么需要这一步：报告目录里的 off_target/treated_only_sites_reads.tsv 只有
soft-clip 的长度与方向（detail 列 = S<n>L / S<n>R），没有读段序列，也没有
CIGAR 里的 I/D 操作。clip 长度相同 != indel 相同，所以那张表核不到
"same indel" 这个层面。本脚本回到 markdup.bam，直接从 CIGAR 取 I/D。

────────────────────────── 证据模型（先定，再跑） ──────────────────────────
研究问题   : 这 6 个脱靶候选位置上，是否存在同一个 indel 在 >1 个编辑克隆里复现？
             （复现 = 真切点的特征；不复现 = 各克隆各自的背景）
data universe
           : 10 个克隆的 markdup.bam 中，与 cut_left ± WIN 窗口重叠的全部读段。
             不预先用旧的 treated_only_sites_reads.tsv 的 read name 列表封闭输入
             —— 那张表只收 clip 证据，会把 CIGAR 内的 I/D 读段整类排除。
观察/证据单位
           : 一个 distinct indel = (chrom, 左锚定坐标, 类型 I/D, 长度, 序列)。
             D 的序列取参考序列；I 的序列取读段 SEQ。
             同一 indel 在同一克隆里出现多条读段，仍只算该克隆持有它一次。
判定指标   : 每个 distinct indel 被多少个【不同克隆】持有（n_clones）。
允许的结论 : 编辑克隆中 max(n_clones) == 1  ⇒ 断言成立（无复现）
             编辑克隆中 max(n_clones) >= 2  ⇒ 断言被证伪，须报告并改报告
分层记录   : primary / secondary / supplementary 分开计数（§2A）。
             secondary 不是额外独立分子，但是定位歧义的直接证据；
             supplementary 不是额外独立分子，但是 split/chimeric 的直接证据。
过滤审计   : 每一步过滤前后的 read 数与原因写入 audit 表，不做无记录的丢弃。

不下结论的事：本脚本只核 "同一 indel 是否跨克隆复现"。它不判断这些 indel 的
生物学来源（比对错误 / 测序错误 / 建库假象 / 真实低频事件），也不重新做脱靶检测。
"""

import subprocess, re, sys, json
from pathlib import Path
from collections import defaultdict
import pandas as pd

PROJ = Path("/home/gao/projects_2026Q4/46_park_wgs")
BAM = PROJ / "analysis/stage0_20261121/bam"
REF = Path("/Work_bio/references/Homo_sapiens/GRCh38/GATK.GRCh38/Homo_sapiens_assembly38.fa")
SITES_TSV = PROJ / "custom_research_report_20261127/off_target/treated_only_sites_reads.tsv"
OUTDIR = PROJ / "analysis/stage6_indel_recurrence_20261129"
OUTDIR.mkdir(parents=True, exist_ok=True)

WIN = 50          # cut_left ± WIN，覆盖 NHEJ 产物的常见跨度
MIN_MAPQ = 0      # 不设 MAPQ 门槛：先全收，再在 audit 里分层看（§2A）

CLONES = {
    "Ctr_1": "control", "Ctr_2": "control", "Ctr_3": "control",
    "Sample_1": "treated", "Sample_2": "treated", "Sample_3": "treated",
    "Sample_4": "treated", "Sample_5": "treated", "Sample_6": "treated",
    "Sample_7": "treated",
}
CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")


def ref_seq(chrom, start1, end1):
    """取参考序列 [start1, end1] 1-based 闭区间。"""
    out = subprocess.run(
        ["samtools", "faidx", str(REF), f"{chrom}:{start1}-{end1}"],
        capture_output=True, text=True, check=True).stdout
    return "".join(out.split("\n")[1:]).upper()


def indels_in_read(cigar, pos1, seq):
    """从 CIGAR 取出所有 I/D。pos1 = POS (1-based 左端)。
    返回 [(type, ref_anchor_1based, length, inserted_seq_or_None), ...]
    ref_anchor = indel 之前最后一个参考碱基的 1-based 坐标。"""
    out = []
    rpos = pos1          # 下一个将要消耗的参考坐标
    qpos = 0             # 读段内偏移（SEQ 里的索引）
    for n, op in CIGAR_RE.findall(cigar):
        n = int(n)
        if op in "M=X":
            rpos += n; qpos += n
        elif op == "D":
            out.append(("D", rpos - 1, n, None))
            rpos += n
        elif op == "N":
            rpos += n
        elif op == "I":
            ins = seq[qpos:qpos + n].upper() if seq and seq != "*" else None
            out.append(("I", rpos - 1, n, ins))
            qpos += n
        elif op == "S":
            qpos += n
        elif op == "H":
            pass
    return out


def main():
    sites = (pd.read_csv(SITES_TSV, sep="\t")[["guide", "chrom", "cut_left"]]
             .drop_duplicates())
    loci = (sites[["chrom", "cut_left"]].drop_duplicates()
            .sort_values(["chrom", "cut_left"]).reset_index(drop=True))
    guides_at = (sites.groupby(["chrom", "cut_left"])["guide"]
                 .apply(lambda s: ",".join(sorted(s))).to_dict())
    print(f"[info] 报告称 7 个 edited-only sites = {len(sites)} 个 guide×位置 组合, "
          f"落在 {len(loci)} 个不同基因组位置", flush=True)

    rows, audit = [], []
    for _, L in loci.iterrows():
        chrom, cut = L.chrom, int(L.cut_left)
        lo, hi = cut - WIN, cut + WIN
        region = f"{chrom}:{lo}-{hi}"
        for clone, group in CLONES.items():
            bam = BAM / f"{clone}.markdup.bam"
            p = subprocess.run(["samtools", "view", str(bam), region],
                               capture_output=True, text=True, check=True)
            n_tot = n_sec = n_sup = n_dup = n_unmap = n_noseq = 0
            n_with_indel = 0
            for line in p.stdout.splitlines():
                f = line.split("\t")
                if len(f) < 11:
                    continue
                n_tot += 1
                flag = int(f[1])
                if flag & 4:
                    n_unmap += 1; continue
                if flag & 256:
                    n_sec += 1
                if flag & 2048:
                    n_sup += 1
                if flag & 1024:
                    n_dup += 1
                cigar, pos1, mapq, seq = f[5], int(f[3]), int(f[4]), f[9]
                if cigar == "*":
                    continue
                if seq == "*":
                    n_noseq += 1
                ind = indels_in_read(cigar, pos1, seq)
                ind = [x for x in ind if lo <= x[1] <= hi]
                if ind:
                    n_with_indel += 1
                for typ, anchor, ln, ins in ind:
                    if typ == "D":
                        try:
                            s = ref_seq(chrom, anchor + 1, anchor + ln)
                        except Exception:
                            s = None
                    else:
                        s = ins
                    rows.append(dict(
                        chrom=chrom, cut_left=cut, guide=guides_at[(chrom, cut)],
                        clone=clone, group=group, qname=f[0],
                        indel_type=typ, anchor=anchor, length=ln, seq=s,
                        mapq=mapq, cigar=cigar, pos=pos1,
                        is_secondary=int(bool(flag & 256)),
                        is_supplementary=int(bool(flag & 2048)),
                        is_dup=int(bool(flag & 1024)),
                        dist_to_cut=anchor - cut,
                    ))
            audit.append(dict(chrom=chrom, cut_left=cut, clone=clone, group=group,
                              reads_in_window=n_tot, unmapped_excluded=n_unmap,
                              secondary=n_sec, supplementary=n_sup, flagged_dup=n_dup,
                              seq_absent=n_noseq, reads_with_indel_in_window=n_with_indel))
        print(f"[done] {chrom}:{cut}", flush=True)

    ind_df = pd.DataFrame(rows)
    aud_df = pd.DataFrame(audit)
    ind_df.to_csv(OUTDIR / "indel_records_readlevel.tsv", sep="\t", index=False)
    aud_df.to_csv(OUTDIR / "filter_impact_audit.tsv", sep="\t", index=False)

    if ind_df.empty:
        print("[WARN] 窗口内没有任何 I/D —— 分母为零，不得据此下结论")
        sys.exit(0)

    # indel 身份 key。seq 缺失(None)时退化为 (type,anchor,len)，并标记出来。
    ind_df["seq_known"] = ind_df["seq"].notna()
    ind_df["indel_key"] = (ind_df.chrom + ":" + ind_df.anchor.astype(str) + ":"
                           + ind_df.indel_type + ind_df.length.astype(str)
                           + ":" + ind_df.seq.fillna("NA"))

    # 复现统计：按 distinct indel 数不同克隆
    def recur(df):
        g = (df.groupby(["chrom", "cut_left", "guide", "indel_key", "indel_type", "length"])
               .agg(n_clones=("clone", "nunique"),
                    clones=("clone", lambda s: ",".join(sorted(set(s)))),
                    n_reads=("qname", "nunique"),
                    n_primary_reads=("qname", lambda s: len(s)),
                    min_dist_to_cut=("dist_to_cut", "min"),
                    max_mapq=("mapq", "max"))
               .reset_index().sort_values("n_clones", ascending=False))
        return g

    treated = ind_df[ind_df.group == "treated"]
    all_cl = ind_df

    rec_t = recur(treated)
    rec_a = recur(all_cl)
    rec_t.to_csv(OUTDIR / "indel_recurrence_treated.tsv", sep="\t", index=False)
    rec_a.to_csv(OUTDIR / "indel_recurrence_allclones.tsv", sep="\t", index=False)

    max_t = int(rec_t.n_clones.max())
    max_a = int(rec_a.n_clones.max())
    summary = dict(
        n_guide_site_rows=int(len(sites)), n_distinct_loci=int(len(loci)),
        window_bp=WIN,
        reads_in_windows=int(aud_df.reads_in_window.sum()),
        reads_with_indel=int(aud_df.reads_with_indel_in_window.sum()),
        indel_records=int(len(ind_df)),
        seq_unknown_records=int((~ind_df.seq_known).sum()),
        distinct_indels_treated=int(len(rec_t)),
        max_clones_sharing_one_indel_treated=max_t,
        max_clones_sharing_one_indel_allclones=max_a,
        claim_no_recurrence_among_edited=bool(max_t <= 1),
    )
    (OUTDIR / "summary.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))

    print("\n=== 编辑克隆中被 >1 个克隆共享的 indel（若为空则断言成立）===")
    hit = rec_t[rec_t.n_clones > 1]
    print("（空）" if hit.empty else hit.to_string(index=False))

    print(f"\n[输出] {OUTDIR}")


if __name__ == "__main__":
    main()
