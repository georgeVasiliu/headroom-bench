import random, time, sys, os
D = os.path.dirname(os.path.abspath(__file__))
T0 = time.process_time()
LIM = float(sys.argv[1]); src = sys.argv[2]; out = sys.argv[3]
KREM = int(sys.argv[4]) if len(sys.argv) > 4 else 1
random.seed(int(sys.argv[5]) if len(sys.argv) > 5 else 1)
N = 77
A = [0] * N
E = set()
for ln in open(os.path.join(D, src)):
    t = ln.split()
    if t:
        u, v = int(t[0]), int(t[1]); E.add((min(u, v), max(u, v)))
        A[u] |= 1 << v; A[v] |= 1 << u
def nb(m):
    r = []
    while m:
        l = m & -m; r.append(l.bit_length() - 1); m ^= l
    return r
def ok(a, b):
    Na = A[a]; Nb = A[b]
    la = nb(Na); lb = nb(Nb)
    n2 = 0
    for x in la: n2 |= A[x]
    if n2 & Nb: return False
    msk = ~((1 << a) | (1 << b))
    for x in la:
        Ax = A[x] & msk
        for z in lb:
            if x != z and Ax & A[z]: return False
    return True
allpairs = [(a, b) for a in range(N) for b in range(a + 1, N)]
best = len(E); it = 0; acc = 0
while time.process_time() - T0 < LIM:
    it += 1
    rem = random.sample(sorted(E), KREM)
    for (a, b) in rem:
        E.discard((a, b)); A[a] ^= 1 << b; A[b] ^= 1 << a
    random.shuffle(allpairs)
    added = []
    remset = set(rem)
    for (a, b) in allpairs:
        if (A[a] >> b) & 1 or (a, b) in remset: continue
        if ok(a, b):
            A[a] |= 1 << b; A[b] |= 1 << a; E.add((a, b)); added.append((a, b))
    if len(added) >= KREM:
        acc += 1
        if len(E) > best:
            best = len(E)
            print("it", it, "best", best, "t", time.process_time() - T0, flush=True)
            with open(os.path.join(D, out), "w") as f:
                f.write("\n".join("%d %d" % e for e in sorted(E)) + "\n")
    else:
        for (a, b) in added:
            E.discard((a, b)); A[a] ^= 1 << b; A[b] ^= 1 << a
        # try restoring removed (always valid)
        for (a, b) in rem:
            E.add((a, b)); A[a] |= 1 << b; A[b] |= 1 << a
print("iters", it, "accepted", acc, "best", best)
