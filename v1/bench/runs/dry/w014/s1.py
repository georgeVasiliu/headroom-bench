import random, math, time, sys, os
D = os.path.dirname(os.path.abspath(__file__))
T0 = time.process_time()
LIM = float(sys.argv[1]) if len(sys.argv) > 1 else 40
q = 7
pts = []
for a in range(q):
    for b in range(q):
        pts.append((1, a, b))
for a in range(q):
    pts.append((0, 1, a))
pts.append((0, 0, 1))
M = len(pts)  # 57
adj = [[] for _ in range(2 * M)]
for i, p in enumerate(pts):
    for j, l in enumerate(pts):
        if (p[0] * l[0] + p[1] * l[1] + p[2] * l[2]) % q == 0:
            adj[i].append(M + j); adj[M + j].append(i)
adjs = [set(a) for a in adj]
NV = 2 * M
K = 77
best = -1; bestS = None
results = []
rs = 0
while time.process_time() - T0 < LIM:
    random.seed(rs); rs += 1
    S = set(random.sample(range(NV), K))
    ins = [v in S for v in range(NV)]
    d = [sum(1 for u in adj[v] if ins[u]) for v in range(NV)]
    e = sum(d[v] for v in S) // 2
    Sl = list(S); Ol = [v for v in range(NV) if not ins[v]]
    cb = e; cbS = None
    IT = 120000
    for it in range(IT):
        T = 1.2 * (1 - it / IT) + 0.05
        i = random.randrange(K); j = random.randrange(NV - K)
        v = Sl[i]; u = Ol[j]
        dl = d[u] - d[v] - (1 if u in adjs[v] else 0)
        if dl >= 0 or random.random() < math.exp(dl / T):
            Sl[i] = u; Ol[j] = v; ins[v] = False; ins[u] = True
            for w in adj[v]: d[w] -= 1
            for w in adj[u]: d[w] += 1
            e += dl
            if e > cb:
                cb = e; cbS = list(Sl)
    results.append(cb)
    if cb > best and cbS:
        best = cb; bestS = cbS
        print("restart", rs, "best", best, flush=True)
print("all restarts:", results)
# build graph
idx = {v: i for i, v in enumerate(sorted(bestS))}
A = [set() for _ in range(K)]
for v in bestS:
    for u in adj[v]:
        if u in idx: A[idx[v]].add(idx[u])
def ok(a, b):
    # no simple path of length 3 or 4 from a to b (edge ab absent)
    for x in A[a]:
        if x == b: continue
        for y in A[x]:
            if y == a or y == b: continue
            if b in A[y]: return False
            for z in A[y]:
                if z == x or z == a: continue
                if b in A[z]: return False
    return True
def common(a, b):
    return len(A[a] & A[b])
pairs = [(a, b) for a in range(K) for b in range(a + 1, K) if b not in A[a]]
random.shuffle(pairs)
added = 0
for a, b in pairs:
    # C4: adding ab creates 4-cycle if path length 3; C5 if length 4. paths of length 2 -> triangle ok
    if ok(a, b):
        A[a].add(b); A[b].add(a); added += 1
E = sorted((a, b) for a in range(K) for b in A[a] if a < b)
print("induced", best, "added", added, "total", len(E))
with open(os.path.join(D, "cand1.txt"), "w") as f:
    f.write("\n".join("%d %d" % e for e in E) + "\n")
