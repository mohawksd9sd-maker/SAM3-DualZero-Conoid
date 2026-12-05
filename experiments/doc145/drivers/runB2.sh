#!/bin/bash
cd /workspace/sam3-3cone/experiments/doc145
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
PY=/workspace/sam3/.venv/bin/python; P=/workspace/sam3-3cone-progress.txt
run() { $PY stageB145.py "$@" >> /workspace/sam3-3cone-work/runB2.out 2>&1 || echo "$(date '+%F %T %Z') doc145 FAIL $*" >> $P; }
echo "$(date '+%F %T %Z') doc145 run 2 started" >> $P
for t in nk scale gauge main; do run level $t 2; done
run third main; run third nk
for t in nk gauge main; do run way2 $t 2; done
for t in scale gauge main; do run level $t 3; done
for t in gauge main; do run way2 $t 3; done
echo "$(date '+%F %T %Z') doc145 run 2: levels 2-3 finished" >> $P
for t in scale gauge main; do run level $t 4; done
for t in main gauge; do run way2 $t 4; done
echo "$(date '+%F %T %Z') doc145 run 2: level 4 finished" >> $P
