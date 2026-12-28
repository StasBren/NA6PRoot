# V K PH SC NEV SEED
o=camp/v$1_ph$3_sc$4; ./okuno_sc run $2 lib/$1.txt 227 $5 $6 $o.csv 0.69 $3 $4 0.02 15000 > $o.log 2>&1; echo "$o $?" >> camp/status.txt
