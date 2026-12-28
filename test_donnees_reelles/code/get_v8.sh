# usage: SIGNED=<archive url> bash get_v8.sh YYYY MM   (run from the work folder)
y=$1; p=$2; [ -s v8/${y}_$p.npz ] && exit; mkdir -p t8_$y$p
python3 -I code/zipget.py t8_$y$p year_$y/year_$y/${y}_p$p.npy | grep -v "crc ok"
python3 -W ignore code/prep_v8.py t8_$y$p/${y}_p$p.npy data v8/${y}_$p.npz; rm -f t8_$y$p/${y}_p$p.npy; rmdir t8_$y$p
