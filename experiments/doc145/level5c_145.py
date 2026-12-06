"""Doc 145 addendum 3: level-5 way-2 rerun L5c (140 points seed 2, N = 128 vs 256), criteria criteria145_level5_addendum3.json. Originator: Shawn Dykes."""
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import stageB145 as B
B.cmd_way2(sys.argv[1], 5, ns=140, seed=2, Npts=128)
