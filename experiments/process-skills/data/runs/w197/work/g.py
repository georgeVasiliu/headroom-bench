import random
N=650
def energy(x):
    E=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i]; E+=t*t
    return E
divs=[[] for _ in range(N+1)]
for d in range(1,N+1):
    for m in range(d,N+1,d): divs[m].append(d)
def greedy(seed=0, w=None):
    rnd=random.Random(seed)
    x=[0]*(N+1)
    S={}  # S[d] list of prefix sums
    pref=[[0] for _ in range(N+1)]
    for n in range(1,N+1):
        tot=0
        for d in divs[n]:
            tot+= pref[d][-1]  # S_d(n/d -1) = last prefix sum
        if tot>0: x[n]=-1
        elif tot<0: x[n]=1
        else: x[n]=rnd.choice([1,-1])
        for d in divs[n]:
            pref[d].append(pref[d][-1]+x[n])
    return x
x=greedy(0)
print("greedy",energy(x))
# recursive pairing construction
def rec(k):
    # build sequence by repeatedly pairing
    if k==0: return [1]
    prev=rec(k-1)
    out=[]
    for v in prev:
        out += [v,-v]
    return out
# level structure: x_{2j-1}=y_j, x_{2j}=-y_j  => recursive
y=[1]
while len(y)<N:
    y=[v for v in y for v in (v,-v)]
x=[0]+y[:N]
print("pairing",energy(x))
