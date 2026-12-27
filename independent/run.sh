#!/bin/sh
# Second, independently written check (all 2^(n-2) words, no symmetry reduction). Needs mpmath, sympy, numpy, scipy.
cd "$(dirname "$0")" || exit 1
PY=${PY:-python3}; CXX=${CXX:-c++}; L=../logs/independent.txt; mkdir -p ../logs
$CXX -O2 -ffp-contract=off -std=c++17 -pthread -o bb2 bb2.cpp || exit 1
{ for n in 6 7; do echo "### n=$n, threshold 1.0001 x maximum, whole domain"; ./bb2 $n 1.0001 1e-4
echo "### n=$n, threshold = maximum, outside cubes of radius 1e-4"; RHO=0.0001 ./bb2 $n 1 5e-7; done
echo "### local certificate, radius 1.01e-4"; $PY local2.py 0.000101 BTTB TBBT BTBTB TBTBT; } > $L 2>&1
a=$(grep -c 'undecided=0 -> ALL EXCLUDED' $L); f=$(grep -c 'failures: 0$' $L); c=$(grep -c 'NEGATIVE DEFINITE on cube' $L)
s=$(grep -c 'need lambda-mu\*smax>=0: True' $L); p=$(grep -c 'exactly: True' $L); v=$(grep -c 'identity: True' $L)
echo "exclusion runs $a/4, clean re-verifications $f/4, concavity $c/4, slack $s/4, parallel gradients $p/4, exact values $v/4"
[ "$a$f$c$s$p$v" = 444444 ] && echo "INDEPENDENT CHECK PASSED" || { echo "PROBLEM"; exit 1; }
