import random, math, time, sys, os
D = os.path.dirname(os.path.abspath(__file__))
T0 = time.process_time()
LIM = float(sys.argv[1]); THR = int(sys.argv[2])
q = 7
pts = [(1, a, b) for a in range(q) for b in range(q)] + [(0, 1, a) for a in range(q)] + [(0, 0, 1)]
M = len(pts)
adj = [[] for _ in range(2 * M)]
for i, p in enumerate(pts):
    for j, l in enumerate(pts):
        if (p[0] * l[0] + p[1] * l[1] + p[2] * l[2]) % q == 0:
            adj[i].append(M + j); adj[M + j].append(i)
adjs = [set(a) for a in adj]
NV = 2 * M; K = 77
def nb(m):
    r = []
    while m:
        l = m & -m; r.append(l.bit_length() - 1); m ^= l
    return r
def augment(Sl):
    idx = {v: i for i, v in enumerate(Sl)}
    A = [0] * K
    for v in Sl:
        for u in adj[v]:
            if u in idx: A[idx[v]] |= 1 << idx[u]
    base = sum(bin(x).count("1") for x in A) // 2
    # distance-based prefilter via bitsets
    added = 0
    order = list(range(K)); random.shuffle(order)
    for a in order:
        la = nb(A[a])
        n2 = 0
        for x in la: n2 |= A[x]
        n3 = 0
        for y in nb(n2 & ~(1 << a)): n3 |= A[y]
        # candidates b: not adjacent, no length-3 path (b not in n3)
        cand = ~(A[a] | n3 | (1 << a)) & ((1 << K) - 1)
        for b in nb(cand):
            if (A[a] >> b) & 1: continue
            la = nb(A[a]); lb = nb(A[b])
            n2 = 0
            for x in la: n2 |= A[x]
            if n2 & A[b]: continue
            msk = ~((1 << a) | (1 << b)); good = True
            for x in la:
                Ax = A[x] & msk
                for z in lb:
                    if x != z and Ax & A[z]: good = False; break
                if not good: break
            if good:
                A[a] |= 1 << b; A[b] |= 1 << a; added += 1
    return base + added, added, A
best = 238; rs = 500; naug = 0; npos = 0; hist = {}
while time.process_time() - T0 < LIM:
    random.seed(rs); rs += 1
    S = set(random.sample(range(NV), K))
    ins = [v in S for v in range(NV)]
    d = [sum(1 for u in adj[v] if ins[u]) for v in range(NV)]
    e = sum(d[v] for v in S) // 2
    Sl = list(S); Ol = [v for v in range(NV) if not ins[v]]
    IT = 150000; last = -10000
    for it in range(IT):
        T = 1.2 * (1 - it / IT) + 0.05
        i = random.randrange(K); j = random.randrange(NV - K)
        v = Sl[i]; u = Ol[j]
        dl = d[u] - d[v] - (1 if u in adjs[v] else 0)
        if dl >= 0 or random.random() < math.exp(dl / T):
            Sl[i] = u; Ol[j] = v
            for w in adj[v]: d[w] -= 1
            for w in adj[u]: d[w] += 1
            e += dl
        if e >= THR and it - last > 500:
            last = it
            tot, added, A = augment(Sl)
            naug += 1
            hist[(e, added)] = hist.get((e, added), 0) + 1
            if added: npos += 1
            if tot > best:
                best = tot
                E = sorted((a, b) for a in range(K) for b in nb(A[a]) if a < b)
                with open(os.path.join(D, "cand4.txt"), "w") as f:
                    f.write("\n".join("%d %d" % x for x in E) + "\n")
                print("best", best, "base", e, "added", added, flush=True)
print("naug", naug, "npos", npos, "best", best, "hist", sorted(hist.items()))
