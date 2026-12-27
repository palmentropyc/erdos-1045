#!/bin/sh
# Reproduces every computation used in PROOF.md. PY, THREADS and CXX can be overridden.
cd "$(dirname "$0")" || exit 1
PY=${PY:-python3}; THREADS=${THREADS:-8}; CXX=${CXX:-c++}; mkdir -p logs; bad=0
$CXX -O3 -std=c++17 -ffp-contract=off -fno-fast-math -pthread -o bnb bnb.cpp || exit 1
prove(){ # n expected-number-of-words ; candidate word and threshold come from thresholds.txt
  set -- $1 $2 $(grep "^$1 " thresholds.txt | cut -d' ' -f2-); : > logs/bnb_n$1.txt
  for w in $($PY words.py $1); do d=0; [ $w = $3 ] && d=$1
    ./bnb $1 $w $4 1 3200 $d 1 $THREADS >> logs/bnb_n$1.txt || bad=1; done
  k=$(grep -c 'UNRESOLVED=0 PROVED$' logs/bnb_n$1.txt); echo "n=$1: $k of $2 words proved"; [ "$k" = "$2" ] || bad=1; }
prove 5 3; prove 6 6; prove 7 10
$PY local_cert.py 5,6,7 3200 > logs/local.txt || bad=1; tail -1 logs/local.txt; [ "$(grep -c CERTIFIED, logs/local.txt)" = 3 ] || bad=1
echo "negative controls (all three claims are false, so all must print FAILED):"
: > logs/controls.txt
control(){ ./bnb "$@" $THREADS | tail -1 | grep -o 'PROVED\|FAILED' | tee -a logs/controls.txt; }
control 5 BBT 3190 1 20 0 6
control 6 BTTB 61159.2187 1 3200 0 9
control 5 BTB 8525.571692 1 3200 0 1
[ "$(grep -c FAILED logs/controls.txt)" = 3 ] || bad=1
[ $bad = 0 ] && echo "ALL CHECKS PASSED" || { echo "PROBLEM"; exit 1; }
