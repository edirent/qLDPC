# $1 = code line (without wmax), $2 = start w, $3 = end w, $4 = outfile
for w in $(seq $2 $3); do s=$(date +%s); r=$(echo "$1 $w" | timeout 1500 ./dfscert); echo "w=$w: ${r:-TIMEOUT}  [$(( $(date +%s)-s ))s]" >> $4; case "$r" in *PROVEN*) ;; *) break;; esac; done
