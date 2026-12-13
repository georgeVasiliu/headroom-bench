import sys
def energy(s):
    s=''.join(s.split()); x=[0]+[1 if c=='+' else -1 for c in s]; N=650; E=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i]; E+=t*t
    return E
for p in sys.argv[1:]:
    try: print(p, energy(open(p).read()))
    except Exception as e: print(p,'ERR',e)
