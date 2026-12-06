"""Doc 145 addendum 2: level-5 run L5b driver (way 1: 120 sample points seed 1; way 2: 140 points seed 2), criteria
criteria145_level5_addendum2.json (commit c262f8c). Uses stageB145 unchanged. Originator: Shawn Dykes."""
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import stageB145 as B
a = sys.argv[1:]
if a[0] == "level": B.cmd_level(a[1], 5, ns=120, seed=1)
elif a[0] == "way2": B.cmd_way2(a[1], 5, ns=140, seed=2)
