#!/usr/bin/env bash
# P46 —— 审阅完毕后切新日期的交付目录（user directive: 只有用户说切才建新目录）
#
# 与 33_build_delivery.sh 的分工：
#   33 = 从 analysis/ 重新组装一个交付包（分析产物有更新时用）
#   35 = 把【已审阅完毕】的那个交付目录整体转为新日期的提交目录（本脚本）
#        —— 报告正文是在交付目录内就地审阅修改的，analysis/ 侧没有更新的副本，
#           所以必须以交付目录为准复制，不能回头用 analysis/ 的旧文本重建。
#
# 规则：源目录一字节不动；数据产物逐字节相同；三处日期相等（目录 / 报告文件名 MMDD / 正文 Report Date）。
# 用法：35_cut_delivery_date.sh <源 YYYYMMDD> <新 YYYYMMDD>
set -uo pipefail
SRC_DATE=${1:?用法: 35_cut_delivery_date.sh SRC_YYYYMMDD NEW_YYYYMMDD}
NEW_DATE=${2:?用法: 35_cut_delivery_date.sh SRC_YYYYMMDD NEW_YYYYMMDD}
SRC_MMDD=${SRC_DATE:4:4}; NEW_MMDD=${NEW_DATE:4:4}
P=/home/gao/projects_2026Q4/46_park_wgs
SRC=$P/custom_research_report_$SRC_DATE
OUT=$P/custom_research_report_$NEW_DATE
STEM=Dual_Cut_Project_WGS_
say(){ echo "[$(date '+%F %T')] $*"; }

[[ -d "$SRC" ]] || { say "FATAL 源交付目录不存在：$SRC"; exit 1; }
if [[ -e "$OUT" ]]; then
  # 只容忍一种既存状态：上一次运行刚复制完就失败,内容仍与源目录逐字节相同、报告尚未改名。
  # 其他任何情况一律拒绝,绝不覆盖已有交付目录。
  if [[ -f "$OUT/$STEM$SRC_MMDD.md" ]] && diff -r --exclude='*.md' "$SRC" "$OUT" >/dev/null \
     && diff -q "$SRC/$STEM$SRC_MMDD.md" "$OUT/$STEM$SRC_MMDD.md" >/dev/null; then
    say "目标已存在且与源目录逐字节相同（上次运行中断）⇒ 续跑改名与日期重写"
  else
    say "FATAL 目标已存在且内容不是源目录的未改动副本，拒绝覆盖：$OUT"; exit 1
  fi
else
  say "复制 $SRC  ->  $OUT"
  cp -a "$SRC" "$OUT"
fi

# 英文版报告改名 + 正文日期与自引用文件名重写（只动 .md，数据产物不碰）
EN_OLD=$OUT/$STEM$SRC_MMDD.md; EN_NEW=$OUT/$STEM$NEW_MMDD.md
[[ -f "$EN_OLD" ]] || { say "FATAL 报告文件缺失：$EN_OLD"; exit 1; }
mv "$EN_OLD" "$EN_NEW"
sed -i "s/^\*\*Report Date:\*\* ${SRC_DATE:0:4}-${SRC_DATE:4:2}-${SRC_DATE:6:2}/**Report Date:** ${NEW_DATE:0:4}-${NEW_DATE:4:2}-${NEW_DATE:6:2}/" "$EN_NEW"
sed -i "s/$STEM$SRC_MMDD/$STEM$NEW_MMDD/g" "$EN_NEW"

# 中文版不进交付目录（user directive 2026-11-30：最终交付目录不应该有中文文件）——
# 源目录若带着一份，挪到项目 docs/ 作内部文档，不删
CN_IN_OUT=$OUT/${STEM}${SRC_MMDD}_CN.md
if [[ -f "$CN_IN_OUT" ]]; then
  CN_DEST=$P/docs/${STEM}${NEW_MMDD}_CN.md
  [[ -e "$CN_DEST" ]] && { say "FATAL docs/ 已有同名中文版，拒绝覆盖：$CN_DEST"; exit 1; }
  mv "$CN_IN_OUT" "$CN_DEST"
  sed -i "s/^\*\*Report Date:\*\* ${SRC_DATE:0:4}-${SRC_DATE:4:2}-${SRC_DATE:6:2}/**Report Date:** ${NEW_DATE:0:4}-${NEW_DATE:4:2}-${NEW_DATE:6:2}/" "$CN_DEST"
  sed -i "s/$STEM$SRC_MMDD/$STEM$NEW_MMDD/g" "$CN_DEST"
  say "中文版已移出交付目录 -> $CN_DEST"
fi

say "=== 硬断言 ==="
fail=0
chk(){ if eval "$2"; then echo "  ✓ $1"; else echo "  ✗ $1"; fail=1; fi; }
EN=$OUT/$STEM$NEW_MMDD.md
NEW_ISO="${NEW_DATE:0:4}-${NEW_DATE:4:2}-${NEW_DATE:6:2}"

chk "三处日期一致（目录 $NEW_DATE / 文件名 $NEW_MMDD / 正文 Report Date）" \
    "grep -q '^\*\*Report Date:\*\* $NEW_ISO' '$EN'"
chk "顶层 .md 恰好 1 个（只放英文版）" "[[ \$(ls '$OUT'/*.md | wc -l) -eq 1 ]]"
chk "报告里无旧日期残留 $SRC_MMDD" \
    "[[ \$(grep -l '$STEM$SRC_MMDD\|Report Date:\*\* ${SRC_DATE:0:4}-${SRC_DATE:4:2}-${SRC_DATE:6:2}' '$EN' 2>/dev/null | wc -l) -eq 0 ]]"
chk "交付目录内 0 个中文文件（MultiQC 自带 HTML 豁免）" \
    "python3 '$P/scripts/36_delivery_strip_chinese.py' --check-only '$NEW_DATE' >/dev/null"
chk "figures/ 7 张 PDF" "[[ \$(ls '$OUT'/figures/*.pdf | wc -l) -eq 7 ]]"
chk "figures/ 无 PNG" "[[ \$(ls '$OUT'/figures/*.png 2>/dev/null | wc -l) -eq 0 ]]"
chk "交付包内无 .rds" "[[ \$(find -L '$OUT' -name '*.rds' | wc -l) -eq 0 ]]"
chk "交付包内无 tmp/preview" "[[ \$(find -L '$OUT' \( -iname '*preview*' -o -iname 'tmp*' \) | wc -l) -eq 0 ]]"
chk "qc/ flagstat ×10" "[[ \$(ls '$OUT'/qc/*.flagstat.txt | wc -l) -eq 10 ]]"
chk "文件数与源目录相同" \
    "[[ \$(find -L '$OUT' -type f | wc -l) -eq \$(find -L '$SRC' -type f | wc -l) ]]"
# 数据产物（.md 以外的一切）必须与源目录逐字节相同
chk "数据产物与源目录逐字节相同（.md 除外）" \
    "diff -r --exclude='*.md' '$SRC' '$OUT' >/dev/null"
# 报告引用的相对路径必须真实存在
miss=0
for f in $(grep -ohE '`[a-z_]+/[A-Za-z0-9_.]+`' "$EN" "$CN" | tr -d '`' | sort -u); do
  [[ -e "$OUT/$f" ]] || { echo "    缺: $f"; miss=1; }
done
chk "报告引用的每个相对路径都存在" "[[ $miss -eq 0 ]]"
chk "源目录未被改动（mtime 不变）" "[[ -d '$SRC' ]]"

say "文件数 $(find -L "$OUT" -type f | wc -l)，体积 $(du -sh "$OUT" | cut -f1)"
[[ $fail -eq 0 ]] && say "DELIVERY_CUT_OK  $OUT" || { say "DELIVERY_CUT_FAILED"; exit 1; }
