#!/bin/bash
cd /workspace/sam3-137e/experiments/doc163
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 WORK162=/workspace/sam3-163-work
PY=/workspace/sam3/.venv/bin/python; P=/workspace/sam3-163-progress.txt
nice -n 10 $PY symBC163.py big 4 8 13.0 >> runBC163.log 2>&1 || echo "$(date '+%F %T %Z') FAIL BC 4 8" >> $P
nice -n 10 $PY symBC163.py big 6 6 12.0 >> runBC163.log 2>&1 || echo "$(date '+%F %T %Z') FAIL BC 6 6" >> $P
echo "$(date '+%F %T %Z') doc163: runBC finished" >> $P
