#!/bin/bash
best=999999999
run(){
  ./sa2 $1 $2 $3 $4 $5 $6 $7 > /tmp/out.txt 2>/dev/null
  e=$(awk '{print $4}' /tmp/out.txt)
  echo "seed=$1 cyc=$2 steps=$3 T1=$5 init=$6 ts=$7 -> E=$e"
  if [ -n "$e" ] && [ "$e" -lt "$best" ]; then best=$e; cp best_c.txt best_all.txt; cp best_c.txt init.txt; fi
}
run 41 20 2000000 0 0.5 1 0.2
run 42 20 2000000 0 0.5 1 0.08
run 43 8 6000000 0 0.5 1 0.15
run 44 8 6000000 0 0.5 1 0.4
echo "BEST=$best"
