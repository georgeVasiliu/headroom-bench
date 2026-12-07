import sys, random, time, math, os
import numpy as np
D = os.path.dirname(os.path.abspath(__file__))
T1 = float(sys.argv[1]); T2 = float(sys.argv[2]); seed = int(sys.argv[3])
start = sys.argv[4] if len(sys.argv) > 4 else None
random.seed(seed); np.random.seed(seed)
N = 77
t0 = time.process_time()

def save(A, name):
    with open(os.path.join(D, name), 'w') as f:
        for u in range(N):
            for v in range(u + 1, N):
                if A[u, v] > 0:
                    f.write("%d %d\n" % (u, v))

def allowed(A):
    A2 = A @ A
    A3 = A2 @ A
    A4 = A3 @ A
    deg = A.sum(1)
    cn = A2
    sd = (A * deg[None, :]) @ A  # sum of deg of common nbrs
    nonpath = cn * (deg[:, None] + deg[None, :]) + sd - 2 * cn
    ok = (A3 < 0.5) & (np.abs(A4 - nonpath) < 0.5) & (A < 0.5)
    np.fill_diagonal(ok, False)
    return ok

if start:
    A = np.zeros((N, N))
    for ln in open(os.path.join(D, start)):
        t = ln.split()
        if len(t) == 2:
            u, v = int(t[0]), int(t[1]); A[u, v] = A[v, u] = 1
else:
    q = 7
    pts = []
    for a in range(q):
        for b in range(q):
            for c in range(q):
                if (a, b, c) == (0, 0, 0): continue
                f = a if a else (b if b else c)
                if f == 1: pts.append((a, b, c))
    P = len(pts)
    M = 2 * P
    adj = [set() for _ in range(M)]
    for i, p in enumerate(pts):
        for j, l in enumerate(pts):
            if (p[0]*l[0] + p[1]*l[1] + p[2]*l[2]) % q == 0:
                adj[i].add(P + j); adj[P + j].add(i)
    best = -1; bestS = None
    # SA over subsets of size 77
    S = set(random.sample(range(M), N))
    inS = [v in S for v in range(M)]
    dS = [sum(1 for w in adj[v] if inS[w]) for v in range(M)]
    cur = sum(dS[v] for v in S) // 2
    Sl = list(S); Ol = [v for v in range(M) if not inS[v]]
    it = 0
    while True:
        if it % 2000 == 0:
            el = time.process_time() - t0
            if el > T1: break
            T = 2.0 * (1 - el / T1) + 0.05
        it += 1
        i = random.randrange(len(Sl)); j = random.randrange(len(Ol))
        o = Sl[i]; n = Ol[j]
        d = dS[n] - dS[o] - (1 if n in adj[o] else 0)
        if d >= 0 or random.random() < math.exp(d / T):
            inS[o] = False; inS[n] = True
            for w in adj[o]: dS[w] -= 1
            for w in adj[n]: dS[w] += 1
            Sl[i] = n; Ol[j] = o
            cur += d
            if cur > best:
                best = cur; bestS = list(Sl)
    print("phase1 best", best, "iters", it, "points", sum(1 for v in bestS if v < P))
    idx = {v: k for k, v in enumerate(sorted(bestS))}
    A = np.zeros((N, N))
    for v in bestS:
        for w in adj[v]:
            if w in idx: A[idx[v], idx[w]] = 1
    print("degs", sorted(int(x) for x in A.sum(1)))

def fill(A, ban=None):
    added = 0
    while True:
        ok = allowed(A)
        if ban is not None: ok[ban[0], ban[1]] = ok[ban[1], ban[0]] = False;
        us, vs = np.nonzero(np.triu(ok))
        if len(us) == 0: return added
        k = random.randrange(len(us))
        u, v = us[k], vs[k]
        A[u, v] = A[v, u] = 1; added += 1
        ban = None if ban is None else ban

E = int(A.sum() / 2)
E += fill(A)
print("after fill", E)
bestE = E; save(A, "bests_%d.txt" % seed)
it = 0; t1 = time.process_time()
while time.process_time() - t1 < T2:
    it += 1
    k = 1 if random.random() < 0.6 else (2 if random.random() < 0.7 else 3)
    us, vs = np.nonzero(np.triu(A))
    B = A.copy()
    if random.random() < 0.35:
        vv = random.randrange(N); sel = [i for i in range(len(us)) if us[i] == vv or vs[i] == vv]
        if random.random() < 0.5: sel = random.sample(sel, min(len(sel), 4))
        k = len(sel)
    else:
        sel = random.sample(range(len(us)), k)
    for s in sel:
        B[us[s], vs[s]] = B[vs[s], us[s]] = 0
    # add, avoiding re-adding removed edges first
    added = 0
    rem = set((int(us[s]), int(vs[s])) for s in sel)
    while True:
        ok = np.triu(allowed(B))
        a, b = np.nonzero(ok)
        if len(a) == 0: break
        cand = [(int(x), int(y)) for x, y in zip(a, b) if (int(x), int(y)) not in rem]
        if not cand:
            cand = [(int(x), int(y)) for x, y in zip(a, b)]
        u, v = random.choice(cand)
        B[u, v] = B[v, u] = 1; added += 1
    if added >= k or (added == k - 1 and E >= bestE - 2 and random.random() < 0.1):
        if added == k and any((min(x,y),max(x,y)) not in rem for x,y in zip(*np.nonzero(np.triu(B-A) > 0.5))): plat = globals().get("plat",0)+1; globals()["plat"]=plat
        A = B; E += added - k
        if E > bestE:
            bestE = E; save(A, "bests_%d.txt" % seed)
            print("improve", E, "it", it, "t", round(time.process_time() - t0, 1))
print("plateau moves", globals().get("plat",0)); print("final", bestE, "iters", it, "tri", int(np.trace(A @ A @ A) / 6))
print("degs", sorted(int(x) for x in A.sum(1)))
