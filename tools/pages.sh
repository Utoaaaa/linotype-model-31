#!/bin/zsh
# 把 LMP 各章轉成頁面影像，放在 research/raw/pages/（不進版本庫），供建模時查圖。
# 用法：zsh tools/pages.sh            全部主要章節
#       zsh tools/pages.sh 17 19      只轉指定章
cd "${0:A:h}/.."
out=research/raw/pages
mkdir -p $out
ch=($@)
(( ${#ch} )) || ch=(1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 27)
for c in $ch; do
  f=research/raw/lmp/LMP-chapter$c.pdf
  [[ -f $f ]] || continue
  [[ -f $out/LMP-chapter${c}_p001.jpg && -f $out/.done$c ]] && continue
  osascript -l JavaScript tools/pdfpages.js $f $out 1 200 2000 > $out/.done$c
  echo "chapter $c: $(ls $out/LMP-chapter${c}_p*.jpg | wc -l) pages"
done
