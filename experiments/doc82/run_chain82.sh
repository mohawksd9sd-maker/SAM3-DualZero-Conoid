#!/bin/sh
# doc 82 chain: M_W-input grids, then unification for those schemes and the matching-scale variation.
PY=../../.venv/bin/python
for s in mw80.3692 mw80.3559 mw80.3825 mw80.384; do $PY grid82.py $s > log_grid82_$s.txt 2>&1; done
$PY unif82.py full:mw80.3692,full:mw80.3559,full:mw80.3825,full:mw80.384 results_unif82_mw.json > log_unif82_mw.txt 2>&1
$PY unif82.py full:base@Qhalf,full:base@Qtwo,v4mw:mw80.3692 results_unif82_qvar.json > log_unif82_qvar.txt 2>&1
echo CHAIN_DONE > chain82.done
