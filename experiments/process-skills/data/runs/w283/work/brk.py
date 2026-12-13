N=650
def load(p):
    s=''.join(c for c in open(p).read() if c in '+-')
    return [1 if c=='+' else -1 for c in s]
import sys; x=load(sys.argv[1])
tot=0; per=[]
for d in range(1,N+1):
    t=0;e=0;mx=0
    for i in range(d,N+1,d):
        t+=x[i-1];e+=t*t;mx=max(mx,abs(t))
    per.append((e,d,N//d,mx)); tot+=e
print("tot",tot)
per.sort(reverse=True)
print("top20 per-d:",per[:20])
lb=sum((N//d+1)//2 for d in range(1,N+1))
print("trivial LB",lb)
