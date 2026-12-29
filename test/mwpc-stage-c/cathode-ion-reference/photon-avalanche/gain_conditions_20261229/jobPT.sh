# geom mode tag V P T n seed
export GARFIELD_INSTALL=/home/claude/w/b13/gi NA60_HV=$4 NA60_GEOM=$1 NA60_P=$5 NA60_T=$6; cd /home/claude/w/pa; g=grid36.txt; [ $1 = p3 ] && g=gridP3.txt
o=pt/$1_$3_$4_$5; ./photon_ancestry_pt $2 $g $7 $o none $8 > $o.log 2>&1; echo "$o $?" >> pt/status.txt
