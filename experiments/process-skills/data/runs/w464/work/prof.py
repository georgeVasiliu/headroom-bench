import sys
N=650
s=open(sys.argv[1]).read().strip()
x=[0]+[1 if c=='+' else -1 for c in s]
tot=0; rows=[]
for d in range(1,N+1):
    t=0; e=0
    for i in range(d,N+1,d):
        t+=x[i]; e+=t*t
    rows.append((d,N//d,e)); tot+=e
print("total",tot,"score",10**9//tot)
rows.sort(key=lambda r:-r[2])
for d,M,e in rows[:25]: print(d,M,e, round(e/M,2))
print("...")
print("sum rows d>50:",sum(r[2] for r in rows if r[0]>50))
