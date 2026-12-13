N=650
s=open('best_ils.txt').read().replace('\n','').strip()
x=[0]+[1 if c=='+' else -1 for c in s]
Ed=[]
for d in range(1,N+1):
    t=0;e=0
    for i in range(d,N+1,d):
        t+=x[i];e+=t*t
    Ed.append((e,d))
print("E",sum(e for e,d in Ed))
Ed.sort(reverse=True)
print("top d by E:",Ed[:12])
print("bottom:",Ed[-6:])
# d=1 prefix sums
t=0;P=[]
for i in range(1,N+1):
    t+=x[i];P.append(t)
print("d=1 maxabs",max(map(abs,P)),"sumsq",sum(v*v for v in P))
print("first 40 x:",''.join('+' if v>0 else '-' for v in x[1:41]))
print("first 40 P:",P[:40])
# check multiplicativity fraction: count i where x[i]!=x[i//spf]*x[spf]
spf=list(range(N+1))
for p in range(2,N+1):
    if spf[p]==p:
        for q in range(p,N+1,p):
            if spf[q]==q: spf[q]=p
bad=0
for i in range(2,N+1):
    p=spf[i]; j=i//p
    if x[i]!=x[j]*x[p]: bad+=1
print("non-multiplicative count",bad,"of",N-1)
