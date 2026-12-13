#!/bin/bash
best=999999999
run(){
  ./sa2 $1 $2 $3 $4 $5 $6 $7 > /tmp/out.txt 2>/dev/null
  e=$(awk '{print $4}' /tmp/out.txt)
  echo "seed=$1 cyc=$2 steps=$3 T1=$5 init=$6 ts=$7 -> E=$e"
  if [ -n "$e" ] && [ "$e" -lt "$best" ]; then best=$e; cp best_c.txt best_all.txt; fi
}
for cfg in "31 5 20000000 0 0.5 0 0.25" "32 5 20000000 0 0.5 0 0.4" "35 5 20000000 0 0.5 1 0.2" "36 5 20000000 0 0.5 1 0.1"; do
  run $cfg
done
echo "BEST=$best"
