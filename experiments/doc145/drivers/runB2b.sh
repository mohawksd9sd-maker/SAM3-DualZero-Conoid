#!/bin/bash
# waits for runB2.sh, then redoes the level-2 way-2 runs with N = 64/128
cd /workspace/sam3-3cone/experiments/doc145
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
PY=/workspace/sam3/.venv/bin/python; P=/workspace/sam3-3cone-progress.txt
while pgrep -f runB2.sh > /dev/null; do sleep 15; done
for t in nk gauge main; do $PY stageB145.py way2 $t 2 >> /workspace/sam3-3cone-work/runB2.out 2>&1 || echo "$(date '+%F %T %Z') doc145 FAIL way2 $t 2" >> $P; done
echo "$(date '+%F %T %Z') doc145 run 2b (level-2 way 2 with N=64/128) finished" >> $P
