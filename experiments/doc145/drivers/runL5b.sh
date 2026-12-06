#!/bin/bash
W=/workspace/sam3-3cone-work; P=/workspace/sam3-3cone-progress.txt
until grep -q "doc145 level5 run finished" $P; do sleep 20; done
mkdir -p $W/run_L5a; for f in scale_level5.json gauge_level5.json main_level5.json main_way2_level5.json gauge_way2_level5.json scale_eta5.pkl gauge_eta5.pkl main_eta5.pkl; do [ -f $W/$f ] && mv $W/$f $W/run_L5a/; done
cd /workspace/sam3-3cone/experiments/doc145
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2
PY=/workspace/sam3/.venv/bin/python
guard() { a=$(awk '/MemAvailable/{print int($2/1024)}' /proc/meminfo); if [ "$a" -lt 1500 ]; then echo "$(date '+%F %T %Z') doc145 L5b GUARD: only ${a} MB available, waiting" >> $P; sleep 120; guard; fi; }
run() { guard; $PY level5_145.py "$@" >> $W/runL5b.out 2>&1 || echo "$(date '+%F %T %Z') doc145 L5b FAIL $*" >> $P; }
echo "$(date '+%F %T %Z') doc145 level5 run L5b started (run L5a files moved to run_L5a/)" >> $P
for t in scale gauge main; do run level $t; done
for t in main gauge; do run way2 $t; done
echo "$(date '+%F %T %Z') doc145 level5 run L5b finished" >> $P
