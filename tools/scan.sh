#!/bin/zsh
# 由典藏的原始掃描（JP2）取出單頁，存成 JPEG：比 _text.pdf 清楚很多（那一版把照片壓成色塊）。
#
#   zsh tools/scan.sh c51b 129 130        → research/refimg/scan/c51b/p129.jpg、p130.jpg
#   zsh tools/scan.sh c52 160 900x700+1200+300 3     再裁一塊並放大 3 倍 → p160_1200_300.jpg
#
# 書名代號：ep31、ep32、ep5、line49、c51a（Catalog 51 第 1 冊）、c51b（第 2 冊）、c52
# 頁次是 PDF 頁次：C51 第 1 冊＝印刷頁＋10、第 2 冊＝印刷頁－233、C52 前段＝印刷頁＋12／後段＋18
set -e
cd "${0:A:h}/.."
book=$1; shift
src=$(ls -d research/raw/scan/$book/*_jp2 | head -1)
out=research/refimg/scan/$book
mkdir -p $out
one() {
  local f=$(ls $src | grep '\.jp2$' | sed -n "${1}p") p=$(printf 'p%03d' $1)
  [[ -s $out/$p.jpg ]] || sips -s format jpeg -s formatOptions 96 "$src/$f" --out $out/$p.jpg > /dev/null
  echo $out/$p.jpg
}
if [[ ${2:-} == *x*+*+* ]]; then
  one $1 > /dev/null
  p=$(printf 'p%03d' $1); g=(${(s:+:)2}); wh=(${(s:x:)g[1]}); z=${3:-1}
  o=$out/${p}_${g[2]}_${g[3]}.jpg
  ffmpeg -v error -y -i $out/$p.jpg -vf "crop=$wh[1]:$wh[2]:$g[2]:$g[3],scale=iw*$z:-1:flags=lanczos" -q:v 2 -frames:v 1 $o
  echo $o
else
  for n in $@; do one $n; done
fi
