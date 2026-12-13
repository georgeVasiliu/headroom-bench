import sys, numpy as np
N=650
def load(p):
    s=''.join(c for c in open(p).read() if c in '+-')
    return np.array([1 if c=='+' else -1 for c in s],dtype=np.int64)
x=load(sys.argv[1])
print("E",sum(int((np.cumsum(x[d-1::d])**2).sum()) for d in range(1,N+1)))
rows=[]
for d in range(1,N+1):
    s=np.cumsum(x[d-1::d])
    rows.append((d,len(s),int((s*s).sum()),np.abs(s).max()))
tot=sum(r[2] for r in rows)
for r in rows[:20]: print("d=%3d M=%3d cost=%6d max=%3d"%(r[0],r[1],r[2],r[3]))
print("top costs:", sorted(rows,key=lambda r:-r[2])[:12])
print("sum cost for d>100:", sum(r[2] for r in rows if r[0]>100))
print("sum M^2/2 (random-ish):", sum(r[1]*r[1] for r in rows)//2)
# correlation x_i vs x_2i
c=sum(int(x[i-1]*x[2*i-1]) for i in range(1,326))/325
print("corr x_i,x_2i",c)
c=sum(int(x[i-1]*x[i]) for i in range(1,N))/N
print("corr x_i,x_i+1",c)
c=sum(int(x[i-1]*x[i+1]) for i in range(1,N))/N
print("corr x_i,x_i+2",c)
# period-4 pattern counts
print("first 80:", ''.join('+' if v>0 else '-' for v in x[:80]))
