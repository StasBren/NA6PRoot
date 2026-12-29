o=muon/run/$1_sc$5; ./na60_muon muon/lib.txt $2 $3 60000000 $o.csv $4 $5 > $o.log 2>&1; echo "$o $?" >> muon/run/status.txt
