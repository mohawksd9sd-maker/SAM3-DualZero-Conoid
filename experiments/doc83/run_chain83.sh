#!/bin/bash
# Doc 83 chain: 20 unification jobs (full:base at Q = M_S, M_S/2, 2 M_S, and v4mw:base), then done flag.
cd "$(dirname "$0")"
rm -f chain83.done
../../.venv/bin/python unif83.py full:base,full:base@Qhalf,full:base@Qtwo,v4mw:base results_unif83.json > log_unif83.txt 2>&1
echo "exit=$? $(date)" > chain83.done
