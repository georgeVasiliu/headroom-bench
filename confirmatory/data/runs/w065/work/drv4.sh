#!/bin/bash
for s in s_p4 s_alt s_pair s_ideal; do
  cp $s.txt init.txt
  ./sa2 91 6 8000000 0 0.3 1 0.25 >/tmp/o.txt 2>/dev/null
  echo "$s -> $(awk '{print $4}' /tmp/o.txt)"
done
