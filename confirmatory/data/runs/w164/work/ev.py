import sys, random
N=650
def energy(x):
    # x is list length N, 1-indexed internally
    E=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i]; E+=t*t
    return E
def show(x,name):
    E=energy(x); print(name, E, 10**9//E)
# period patterns
def period_pat(pat):
    B=len(pat)
    x=[0]+[pat[(i-1)%B] for i in range(1,N+1)]
    return x
for B in [2,4,8,16,32]:
    # search all patterns of length B with sum 0? too many for 16; use random
    best=None
    if B<=8:
        import itertools
        for bits in itertools.product([1,-1],repeat=B):
            x=period_pat(list(bits)); E=energy(x)
            if best is None or E<best[0]: best=(E,bits)
        print("best period",B,best[0],10**9//best[0],''.join('+' if b>0 else '-' for b in best[1]))
