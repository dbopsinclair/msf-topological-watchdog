f(){ y=$1; p=$2; [ -s compact/${y}_$p.npz ] && return; mkdir -p t_$y$p; python3 -I code/zipget.py t_$y$p year_$y/${y}_p$p.npy >/dev/null && python3 code/compact.py t_$y$p/${y}_p$p.npy compact/${y}_$p.npz; rm -f t_$y$p/${y}_p$p.npy; rmdir t_$y$p; }
export -f f
for y in 2022 2024; do for p in 01 02 03 04 05 06 07 08 09 10 11 12; do echo $y $p; done; done | xargs -P 4 -L 1 bash -c 'f $0 $1'
