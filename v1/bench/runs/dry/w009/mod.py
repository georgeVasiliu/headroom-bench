import sys, random, time, os
N = 23
WD = os.path.dirname(os.path.abspath(__file__))
TL = float(sys.argv[1]); seed = int(sys.argv[2]); m = int(sys.argv[3])
random.seed(seed)
inv3 = [k for k in range(m) if (3 * k) % m == 1][0]
V = m * m
edges = set()
for P in range(V):
    for Q in range(V):
        if P == Q: continue
        rx = ((P // m + 2 * (Q // m)) * inv3) % m; ry = ((P % m + 2 * (Q % m)) * inv3) % m
        edges.add(frozenset((P, Q, rx * m + ry)))
adj = [[] for _ in range(V)]
for e in edges:
    e = list(e)
    if len(e) == 2:
        a, b = e
        adj[a].append((b, b)); adj[b].append((a, a))
    else:
        a, b, c = e
        adj[a].append((b, c)); adj[b].append((a, c)); adj[c].append((a, b))
inS = [0] * V; block = [0] * V
def add(u):
    inS[u] = 1
    for a, b in adj[u]:
        if inS[a]:
            if not inS[b]: block[b] += 1
        elif inS[b] or a == b: block[a] += 1
def rem(u):
    inS[u] = 0
    for a, b in adj[u]:
        if inS[a]:
            if not inS[b]: block[b] -= 1
        elif inS[b] or a == b: block[a] -= 1
size = 0; best = 0; bestS = []
tabu = [0] * V
it = 0; last_imp = 0
t0 = time.process_time()
rng = range(V)
STALL = 5000
while True:
    it += 1
    if it % 256 == 0 and time.process_time() - t0 > TL: break
    free = [v for v in rng if not inS[v] and block[v] == 0]
    if free:
        nt = [v for v in free if tabu[v] <= it]
        v = random.choice(nt if nt else free)
        add(v); size += 1
        if size > best:
            best = size; bestS = [v for v in rng if inS[v]]; last_imp = it
        continue
    if it - last_imp > STALL:
        for v in rng:
            if inS[v]: rem(v)
        size = 0; last_imp = it
        continue
    ones = [v for v in rng if not inS[v] and block[v] == 1 and tabu[v] <= it]
    if ones:
        v = random.choice(ones)
        for a, b in adj[v]:
            if inS[a] and inS[b]: break
        u = a if random.random() < 0.5 else b
        rem(u); tabu[u] = it + random.randint(4, 14)
        add(v)
    else:
        cand = [v for v in rng if not inS[v]]
        v = random.choice(cand)
        for a, b in adj[v]:
            if inS[a] and inS[b]:
                u = a if random.random() < 0.5 else b
                rem(u); size -= 1; tabu[u] = it + random.randint(4, 14)
        add(v); size += 1
bs = set(bestS)
bl = (0, 0, 0)
for sx in range(m):
    for sy in range(m):
        c = sum(1 for x in range(N) for y in range(N) if ((x + sx) % m) * m + (y + sy) % m in bs)
        if c > bl[0]: bl = (c, sx, sy)
c, sx, sy = bl
print("m", m, "A", best, "dens %.3f" % (best / V), "lift", c, "iters", it)
with open(os.path.join(WD, "mod_%d.txt" % m), 'w') as f:
    for x in range(N):
        for y in range(N):
            if ((x + sx) % m) * m + (y + sy) % m in bs: f.write("%d %d\n" % (x, y))
for x in range(m):
    print(''.join('#' if x * m + y in bs else '.' for y in range(m)))
