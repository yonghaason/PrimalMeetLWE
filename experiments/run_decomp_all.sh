#!/bin/bash
cd /home/yongha/PrimalMeetLWE/experiments
QGRID="10,12,14,16,18,20,24,28,34,42,50"
R=300; T=12; SEED=2024
dec(){ python3 run_decomp.py --tag "$1" --m "$2" --d "$3" --h "$4" --w1 "$5" --w2 "$6" --repeat $R --threads $T --seed $SEED --qs $QGRID > "logdec_$1.txt" 2>&1; }
dec baseline 30 30 10 6 3 &
dec tiny     30 30 8  4 2 &
dec h8w16    30 30 8  6 3 &
wait
dec w2hi     30 30 10 6 4 &
dec h12      30 30 12 6 3 &
wait
echo "DECOMP DONE"
