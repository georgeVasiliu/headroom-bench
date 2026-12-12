N=650
def E(x):  # x list of +-1 index 0..N-1 for positions 1..N
    e=0
    for d in range(1,N+1):
        t=0
        for i in range(d-1,N,d):
            t+=x[i]; e+=t*t
    return e
def tm(n): # (-1)^{s2(n)}
    return -1 if bin(n).count('1')&1 else 1
tests={}
tests['alt']=[(-1)**i for i in range(N)]
for c in range(0,8):
    tests['tm%d'%c]=[tm(i+c) for i in range(N)]
# tm with 2-adic / ruler variants
for c in range(8):
    tests['tm_off_%d'%c]=[tm(i+1+c) for i in range(N)]
for k,v in tests.items():
    print(k, E(v))
