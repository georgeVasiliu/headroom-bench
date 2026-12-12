import sys
N=650
s=[c for c in open(sys.argv[1]).read() if c in '+-']
x=[0]+[1 if c=='+' else -1 for c in s]
bym={}; byd={}; tot=0
for d in range(1,N+1):
    t=0
    for m,i in enumerate(range(d,N+1,d),1):
        t+=x[i]; bym[m]=bym.get(m,0)+t*t; byd[d]=byd.get(d,0)+t*t; tot+=t*t
print("total",tot)
print("by m:",[(m,bym[m],N//m) for m in range(1,25)])
print("top d:",sorted(byd.items(),key=lambda t:-t[1])[:15])
