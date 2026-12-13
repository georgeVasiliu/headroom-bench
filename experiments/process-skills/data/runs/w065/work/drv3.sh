#!/bin/bash
best=999999999
for lev in 0 1 2 3 4 5 6; do
  ./sa3 71 1 6000000 0 0.3 1 0.25 $lev >/tmp/o.txt 2>/dev/null
  e=$(awk '{print $4}' /tmp/o.txt); echo "lev=$lev E=$e"
done
for round in 1 2 3; do
for lev in 0 1 2 3 4 5 6; do
  ./sa3 8$round 1 4000000 0 0.2 1 0.15 $lev >/tmp/o.txt 2>/dev/null
  e=$(awk '{print $4}' /tmp/o.txt); echo "r=$round lev=$lev E=$e"
  cp best_c.txt init.txt
done
done
