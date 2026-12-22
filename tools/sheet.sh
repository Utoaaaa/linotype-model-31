#!/bin/zsh
# 把多張圖排成格狀總覽圖（用 ffmpeg，不需要額外套件）
# 用法：tools/sheet.sh <輸出.jpg> <欄數> <每格寬> <每格高> <圖1> <圖2> ...
out=$1; cols=$2; w=$(( $3/2*2 )); h=$(( $4/2*2 )); shift 4
n=$#
in=(); fc=""; i=0
for f in "$@"; do
  in+=(-i "$f")
  fc+="[$i:v]scale=${w}:${h}:force_original_aspect_ratio=decrease:force_divisible_by=2,pad=${w}:${h}:(ow-iw)/2:(oh-ih)/2:color=white,setsar=1[v$i];"
  i=$((i+1))
done
if (( n == 1 )); then
  ffmpeg -v error -y $in -vf "scale=${w}:${h}:force_original_aspect_ratio=decrease" -q:v 3 -frames:v 1 "$out"; exit
fi
lay=""; for ((k=0;k<n;k++)); do
  fc+="[v$k]"; x=$(( (k%cols)*w )); y=$(( (k/cols)*h )); lay+="${x}_${y}|"
done
fc+="xstack=inputs=${n}:layout=${lay%|}:fill=white[o]"
ffmpeg -v error -y $in -filter_complex "$fc" -map "[o]" -q:v 3 -frames:v 1 "$out"
