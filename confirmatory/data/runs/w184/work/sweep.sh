for T0 in 200 100 50 20 8; do
 for T1 in 0.5 0.05; do
  for st in 200000; do
   ./sa 7 $T0 $T1 $st 10 /tmp/sw.txt 1e9 2>/dev/null >/dev/null
   echo "T0=$T0 T1=$T1 st=$st"
  done
 done
done
