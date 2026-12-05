#!/bin/bash
cd /workspace/sam3-3cone/experiments/doc145
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
PY=/workspace/sam3/.venv/bin/python; P=/workspace/sam3-3cone-progress.txt
run() { $PY stageB145.py "$@" >> /workspace/sam3-3cone-work/runB.out 2>&1 || echo "$(date '+%F %T %Z') doc145 FAIL $*" >> $P; }
run way2 nk 2
run level gauge 2; run way2 gauge 2
run level main 3; run way2 main 3
run level gauge 3; run way2 gauge 3
run level scale 3
echo "$(date '+%F %T %Z') doc145 levels 2-3 batch finished" >> $P
run level main 4; run way2 main 4
run level gauge 4; run level scale 4
echo "$(date '+%F %T %Z') doc145 level 4 batch finished" >> $P
