#!/bin/bash
W=/workspace/sam3-3cone-work; P=/workspace/sam3-3cone-progress.txt
mkdir -p $W/run_L5b_way2_N64; for t in main gauge; do [ -f $W/${t}_way2_level5.json ] && mv $W/${t}_way2_level5.json $W/run_L5b_way2_N64/; done
cd /workspace/sam3-3cone/experiments/doc145; export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
echo "$(date '+%F %T %Z') doc145 level5 run L5c (way 2, N=128/256) started" >> $P
for t in main gauge; do /workspace/sam3/.venv/bin/python level5c_145.py $t >> $W/runL5c.out 2>&1 || echo "$(date '+%F %T %Z') doc145 L5c FAIL $t" >> $P; done
echo "$(date '+%F %T %Z') doc145 level5 run L5c finished" >> $P
