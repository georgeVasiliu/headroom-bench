import random, math, time, sys, os
D = os.path.dirname(os.path.abspath(__file__))
T0 = time.process_time()
LIM = float(sys.argv[1]); q = int(sys.argv[2]); IT = int(sys.argv[3]); out = sys.argv[4]
TH = float(sys.argv[5]) if len(sys.argv) > 5 else 1.2
if q == 8:
    def mul(a, b):
        r = 0
        for i in range(3):
            if (b >> i) & 1: r ^= a << i
        for i in (4, 3):
            if (r >> i) & 1: r ^= 0b1011 << (i - 3)
        return r
    add = lambda a, b: a ^ b
elif q == 9:
    # GF(9) = F3[i], i^2=-1 ; element = a+3b
    def mul(x, y):
        a, b = x % 3, x // 3; c, d = y % 3, y // 3
        return (a * c - b * d) % 3 + 3 * ((a * d + b * c) % 3)
    add = lambda x, y: (x % 3 + y % 3) % 3 + 3 * ((x // 3 + y // 3) % 3)
else:
    mul = lambda a, b: a * b % q
    add = lambda a, b: (a + b) % q
pts = [(1, a, b) for a in range(q) for b in range(q)] + [(0, 1, a) for a in range(q)] + [(0, 0, 1)]
M = len(pts)
adj = [[] for _ in range(2 * M)]
for i, p in enumerate(pts):
    for j, l in enumerate(pts):
        if add(add(mul(p[0], l[0]), mul(p[1], l[1])), mul(p[2], l[2])) == 0:
            adj[i].append(M + j); adj[M + j].append(i)
assert all(len(a) == q + 1 for a in adj)
adjs = [set(a) for a in adj]
NV = 2 * M
K = 77
best = -1; bestS = None
results = []
rs = 100
def save():
    idx = {v: i for i, v in enumerate(sorted(bestS))}
    E = sorted((idx[v], idx[u]) for v in bestS for u in adj[v] if u in idx and idx[v] < idx[u])
    with open(os.path.join(D, out), "w") as f:
        f.write("\n".join("%d %d" % e for e in E) + "\n")
while time.process_time() - T0 < LIM:
    random.seed(rs); rs += 1
    S = set(random.sample(range(NV), K))
    ins = [v in S for v in range(NV)]
    d = [sum(1 for u in adj[v] if ins[u]) for v in range(NV)]
    e = sum(d[v] for v in S) // 2
    Sl = list(S); Ol = [v for v in range(NV) if not ins[v]]
    cb = e; cbS = list(Sl)
    for it in range(IT):
        T = TH * (1 - it / IT) + 0.05
        i = random.randrange(K); j = random.randrange(NV - K)
        v = Sl[i]; u = Ol[j]
        dl = d[u] - d[v] - (1 if u in adjs[v] else 0)
        if dl >= 0 or random.random() < math.exp(dl / T):
            Sl[i] = u; Ol[j] = v
            for w in adj[v]: d[w] -= 1
            for w in adj[u]: d[w] += 1
            e += dl
            if e > cb:
                cb = e; cbS = list(Sl)
    results.append(cb)
    if cb > best:
        best = cb; bestS = cbS; save()
        print("restart", rs, "best", best, flush=True)
print("q", q, "results:", results)
