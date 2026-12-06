#!/bin/bash
cd /workspace/sam3-137e/experiments/doc162/addendum1
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4
PY=/workspace/sam3/.venv/bin/python
for st in sectors e7 e4; do nice -n 5 $PY explain162a1.py $st >> a1_$st.log 2>&1 || echo "$(date '+%F %T %Z') a1 FAIL $st" >> /workspace/sam3-13-progress.txt; done
echo "$(date '+%F %T %Z') doc162-addendum1: run_a1 finished" >> /workspace/sam3-13-progress.txt
