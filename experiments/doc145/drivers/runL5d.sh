#!/bin/bash
W=/workspace/sam3-3cone-work; P=/workspace/sam3-3cone-progress.txt
cd /workspace/sam3-3cone/experiments/doc145; export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
guard() { a=$(awk '/MemAvailable/{print int($2/1024)}' /proc/meminfo); if [ "$a" -lt 1500 ]; then echo "$(date '+%F %T %Z') doc145 L5d GUARD: ${a} MB available, waiting" >> $P; sleep 120; guard; fi; }
echo "$(date '+%F %T %Z') doc145 level5 run L5d started (250 pts seed 3, N=128/256; order: gauge D, gauge X, main D, main X)" >> $P
for job in "gauge D" "gauge X" "main D" "main X"; do guard; /workspace/sam3/.venv/bin/python level5d_145.py way2 $job >> $W/runL5d.out 2>&1 || echo "$(date '+%F %T %Z') doc145 L5d FAIL $job" >> $P; done
echo "$(date '+%F %T %Z') doc145 level5 run L5d finished" >> $P
