#!/bin/bash
# Run remaining configs with a concurrency cap of 4 (16 threads each = 64 cores).
cd /home/yongha/PrimalMeetLWE/experiments
QGRID="10,12,14,16,18,20,24,28,34,42,50"
R=200
T=16
SEED=12345

run() { # tag m d h w1 w2
  python3 run_sweep.py --tag "$1" --m "$2" --d "$3" --h "$4" --w1 "$5" --w2 "$6" \
    --repeat $R --threads $T --seed $SEED --qs $QGRID > "logs_$1.txt" 2>&1
}

# Each job in background; cap concurrency with `wait` after every 4.
run w2hi   30 30 10 6 4 &   # R2 large (top-stage exponent up)
run h12    30 30 12 6 3 &   # R1 small (eps1=0): R1=924
run h8w16  30 30 8  6 3 &   # R1 large (eps1=2): R1=25872
run tiny   30 30 8  4 2 &   # everything small: R1=70,R2=6
wait

run d24    30 24 10 6 3 &   # smaller secret dim
run d36    30 36 10 6 3 &   # larger secret dim
run m25    25 30 10 6 3 &   # fewer LWE samples
run m40    40 30 10 6 3 &   # more LWE samples
wait

echo "ALL DONE"
