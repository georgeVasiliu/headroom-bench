#!/bin/bash
cd /work
bestE=$(python3 -c "
N=650
s=''.join(c for c in open('solution.txt').read() if c in '+-')
x=[0]+[1 if c=='+' else -1 for c in s]
E=0
for d in range(1,N+1):
    t=0
    for i in range(d,N+1,d):
        t+=x[i]; E+=t*t
print(E)")
echo "start bestE=$bestE"
run(){ # seed tlim iters kick thresh out init
  res=$(./s4 $1 $2 $3 $4 $5 $6 $7)
  E=$(echo $res | cut -d' ' -f1)
  R=$(echo $res | cut -d' ' -f3)
  echo "run seed=$1 t=$2 init=$7 E=$E rounds=$R"
  if [ "$E" -lt "$bestE" ]; then bestE=$E; cp $6 solution.txt; echo "NEW BEST $E"; fi
}
run 11 25 3000000 8 20 /work/r1.txt -
run 12 25 3000000 8 20 /work/r2.txt solution.txt
run 13 20 3000000 8 20 /work/r3.txt solution.txt
echo "final bestE=$bestE"
python3 verify.py solution.txt
