import itertools, random
def ev(A):
    A=list(A); s=set(); p=set()
    for i in range(len(A)):
        ai=A[i]
        for j in range(i,len(A)):
            s.add(ai+A[j]); p.add(ai*A[j])
    return len(s),len(p)
best=(10**9,None)
def show(name,A):
    global best
    A=sorted(set(A))
    if len(A)!=100 or max(A)>10**9: return
    s,p=ev(A)
    if s+p<best[0]: best=(s+p,name,A); print("BEST",s,p,s+p,name)
# k=5 shapes: sizes summing to 100, level i has odds 1..2c_i-1 times 2^i
def shapes(k,total):
    if k==1: yield (total,); return
    for c in range(1,total-k+2):
        for rest in shapes(k-1,total-c):
            yield (c,)+rest
for k in [3,4,5,6]:
    for sh in shapes(k,100):
        A=[(2**i)*o for i,c in enumerate(sh) for o in range(1,2*c,2)]
        show("k%d %s"%(k,sh),A)
print("done",best[0])
