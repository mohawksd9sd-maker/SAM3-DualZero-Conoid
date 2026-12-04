#!/bin/bash
# Doc 86: all MadGraph5_aMC@NLO 3.5.6 steps (Python 3.11 venv; MG5 does not run under Python 3.13).
# 1) process generation, 2) LO sparticle-pair cross-sections, 3) NLO K-factor of Drell-Yan l+l-.  Framework: Shawn Dykes.
MG=/workspace/tools/mg5/MG5_aMC_v3_5_6/bin/mg5_aMC; PY=/workspace/tools/mg5/venv/bin/python
cd "$(dirname "$0")"; D=$(pwd)
cat > mg_procs86.txt <<'CARD'
set auto_update 0
set automatic_html_opening False
import model MSSM_SLHA2-full
define slx- = el- er- mul- mur- ta2-
define slx+ = el+ er+ mul+ mur+ ta2+
define sv = sve svm svt
define svb = sve~ svm~ svt~
define ew = n1 n2 n3 n4 x1+ x1- x2+ x2-
generate p p > ta1- ta1+
output mg_direct -f
generate p p > slx- slx+
add process p p > ta1- slx+
add process p p > ta1+ slx-
add process p p > sv svb
add process p p > slx- svb
add process p p > slx+ sv
add process p p > ta1- svb
add process p p > ta1+ sv
add process p p > ew ew
output mg_cascade -f
CARD
cat > mg_nlo_dy86.txt <<'CARD'
set auto_update 0
set automatic_html_opening False
import model loop_sm-no_b_mass
generate p p > e+ e- [QCD]
output mg_dy_nlo -f
CARD
$PY $MG mg_procs86.txt > log_mg_generate86.txt 2>&1
$PY $MG mg_nlo_dy86.txt > log_mg_dy_nlo_gen86.txt 2>&1
# ---- LO sparticle pairs (was mg_lo86.sh) ----
: > mg_lo86.dat
for T in r2_0.5_0 r2_0.75_-0.2 b2_0.3_-0.6 b2_0.8_-0.6 b2_0_0; do for E in 6500 7000; do for P in direct cascade; do
  n=${T}_${E}
  printf "launch mg_$P -n $n\n0\nset run_card ebeam1 $E\nset run_card ebeam2 $E\nset run_card nevents 2000\nset run_card use_syst False\n$D/slha/${T}_mg.slha\ndone\n" > /tmp/lo_$P_$n.txt
  timeout 1500 $PY $MG /tmp/lo_$P_$n.txt > /tmp/lo_${P}_$n.log 2>&1
  x=$(grep "Cross-section :" /tmp/lo_${P}_$n.log | tail -1 | awk '{print $3, $5}')
  echo "$T $E $P $x" | tee -a mg_lo86.dat
done; done; done
# ---- NLO K-factor (was kfactor86.sh) ----
: > kfactor86.dat
for E in 6500 7000; do for M in 1746 3144 5552 6708 7612; do for O in LO NLO; do
  n=k_${E}_${M}_${O}
  printf "launch mg_dy_nlo -n $n\nfixed_order=ON\norder=$O\n0\nset ebeam1 $E\nset ebeam2 $E\nset mll_sf $M\nset req_acc_FO 0.01\ndone\n" > /tmp/$n.txt
  timeout 900 $PY $MG /tmp/$n.txt > /tmp/$n.log 2>&1
  x=$(grep -A0 "Total cross section:" /tmp/$n.log | tail -1 | awk '{print $4, $6}')
  echo "$E $M $O $x" | tee -a kfactor86.dat
done; done; done
