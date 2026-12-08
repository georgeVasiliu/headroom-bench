import itertools,subprocess
def idx(a,b): return a*11+b
def build(S):
    E=set()
    for a in range(7):
        for b in range(11):
            u=idx(a,b)
            for (da,db) in S:
                v=idx((a+da)%7,(b+db)%11)
                E.add((min(u,v),max(u,v)))
    return E
def check(E):
    open('/tmp/t.txt','w').write("".join("%d %d\n"%e for e in sorted(E)))
    return subprocess.run(['python3','verify.py','/tmp/t.txt'],capture_output=True,text=True).stdout.strip()
cands=[]
# A in Z7 symmetric size 4 (no 0), B in Z11 symmetric size 4 (no 0)
As=[{(1,0),(6,0),(2,0),(5,0)},{(1,0),(6,0),(3,0),(4,0)},{(2,0),(5,0),(3,0),(4,0)}]
Bs=set()
for c in range(1,6):
    for d in range(c+1,11):
        if d==11-c: continue
        Bs.add(frozenset([(0,c),(0,11-c),(0,d),(0,11-d)]))
for A in As:
    for B in Bs:
        S=set(A)|set(B)
        if len(S)!=8: continue
        E=build(S)
        r=check(E)
        print(sorted(S),len(E),r)

    break
