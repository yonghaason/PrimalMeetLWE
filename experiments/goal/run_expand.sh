#!/bin/bash
cd "$(dirname "$0")"
# wait for child-type runs to finish (free cores)
while pgrep -f run_goal_childtype.py >/dev/null; do sleep 30; done
sleep 5
# 6 additional configs (decomp: dist/pern for thinned validation), sequential, 30 threads each
python3 run_goal_decomp.py --tag d24  --m 30 --d 24 --h 10 --w1 6 --w2 3 --repeat 2000 --threads 30 --seed 2024
python3 run_goal_decomp.py --tag d36  --m 30 --d 36 --h 10 --w1 6 --w2 3 --repeat 2000 --threads 30 --seed 2024
python3 run_goal_decomp.py --tag h12  --m 30 --d 30 --h 12 --w1 6 --w2 3 --repeat 2000 --threads 30 --seed 2024
python3 run_goal_decomp.py --tag m25  --m 25 --d 30 --h 10 --w1 6 --w2 3 --repeat 2000 --threads 30 --seed 2024
python3 run_goal_decomp.py --tag m40  --m 40 --d 30 --h 10 --w1 6 --w2 3 --repeat 2000 --threads 30 --seed 2024
python3 run_goal_decomp.py --tag w2hi --m 30 --d 30 --h 10 --w1 6 --w2 4 --repeat 2000 --threads 30 --seed 2024
echo "EXPAND_DONE" > logs/expand.done
