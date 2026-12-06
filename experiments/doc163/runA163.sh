#!/bin/bash
# doc 163 part A queue: cheapest first; niced, 4 BLAS threads, resumable
cd /workspace/sam3-137e/experiments/doc163
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 WORK162=/workspace/sam3-163-work
PY=/workspace/sam3/.venv/bin/python; P=/workspace/sam3-163-progress.txt
for pq in "14 0" "16 0" "18 0" "0 14" "0 16" "12 2" "0 18" "14 2" "10 4" "2 12"; do
  nice -n 10 $PY partA163.py build $pq >> runA163.log 2>&1 || echo "$(date '+%F %T %Z') FAIL build $pq" >> $P
  nice -n 10 $PY partA163.py test $pq >> runA163.log 2>&1 || echo "$(date '+%F %T %Z') FAIL test $pq" >> $P
done
echo "$(date '+%F %T %Z') doc163: runA finished" >> $P
