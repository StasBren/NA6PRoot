o=na60/$1_sc$3; ./na60_sc run 318.09 lib/na60.txt 1 150 $4 $o.csv $2 1 $3 0.02 15000 3 256 72 > $o.log 2>&1; echo "$o $?" >> na60/status.txt
