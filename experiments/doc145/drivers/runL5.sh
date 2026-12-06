#!/bin/bash
cd /workspace/sam3-3cone/experiments/doc145
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
PY=/workspace/sam3/.venv/bin/python; P=/workspace/sam3-3cone-progress.txt
guard() { a=$(awk '/MemAvailable/{print int($2/1024)}' /proc/meminfo); if [ "$a" -lt 1500 ]; then echo "$(date '+%F %T %Z') doc145 level5 GUARD: only ${a} MB available, waiting" >> $P; sleep 120; guard; fi; }
run() { guard; $PY "$@" >> /workspace/sam3-3cone-work/runL5.out 2>&1 || echo "$(date '+%F %T %Z') doc145 level5 FAIL $*" >> $P; }
echo "$(date '+%F %T %Z') doc145 level5 run started" >> $P
run build5_145.py
for t in scale gauge main; do run stageB145.py level $t 5; done
for t in main gauge; do run stageB145.py way2 $t 5; done
echo "$(date '+%F %T %Z') doc145 level5 run finished" >> $P
