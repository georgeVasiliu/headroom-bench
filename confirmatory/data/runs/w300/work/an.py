N=650
s=open('best_bh.txt').read().strip()
x=[0]+[1 if c=='+' else -1 for c in s]
tot={}
for d in range(1,N+1):
    t=0
    for m in range(1,N//d+1):
        t+=x[m*d]; tot[m]=tot.get(m,0)+t*t
E=sum(tot.values())
print("E",E)
import math
cum=0
for m in range(1,40):
    cum+=tot[m]
    print(m, tot[m], "cum",cum, "pairs",N//m)
print("sum all",E)
print("m>=40 total",E-cum)
# check multiplicativity-ish: is x_i x_j == x_ij?
bad=0
for i in range(1,N+1):
    for j in range(1,N+1):
        if i*j<=N and x[i]*x[j]!=x[i*j]: bad+=1
print("nonmult pairs",bad)
