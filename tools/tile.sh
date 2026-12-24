# 照片與模型圖的同一小塊並排放大（左＝照片、右＝模型），用來 1:1 找差異
# 用法：zsh tools/tile.sh <front|left|right|h1|h5|h6|h9|h10|h11|h12|h49> <x> <y> <w> <h> <輸出.jpg> <模型圖資料夾>
#   x y w h 是照片的像素；模型圖用 tools/shots.py 的 photo_<視角>.jpg（尺寸和照片相同）
ROOT=${0:A:h:h}
cd $ROOT
typeset -A P
P=(front commons/wp_front left commons/wp_left right commons/wp_right h1 ep31_hi/p008 h2 ep31_hi/p010 h3 ep31_hi/p012 h5 ep31_hi/p014 h6 ep31_hi/p016 h7 ep31_hi/p018r h9 ep31_hi/p022 h10 ep31_hi/p024r h11 ep31_hi/p026 h12 ep31_hi/p028 h49 line49_hi/p004)
F="eq=gamma=1.4"
[[ $1 == h* ]] && F="curves=all='0/0 0.06/0.3 0.2/0.62 0.5/0.9 1/1'"
C=$4:$5:$2:$3
T=$(mktemp -d)
ffmpeg -y -loglevel error -i research/refimg/${P[$1]}.jpg -vf "crop=$C,$F,scale=1000:-2:flags=lanczos" $T/a.jpg < /dev/null &&
ffmpeg -y -loglevel error -i $7/photo_$1.jpg -vf "crop=$C,scale=1000:-2:flags=lanczos" $T/b.jpg < /dev/null &&
ffmpeg -y -loglevel error -i $T/a.jpg -i $T/b.jpg -filter_complex hstack $6 < /dev/null
