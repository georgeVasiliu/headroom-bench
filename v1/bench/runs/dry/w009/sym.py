import sys, random, time, os
N = 23; M = N - 1
WD = os.path.dirname(os.path.abspath(__file__))
TL = float(sys.argv[1]); seed = int(sys.argv[2]); grp = sys.argv[3]
STALL = int(sys.argv[4]) if len(sys.argv) > 4 else 20000
random.seed(seed)
I = lambda x, y: (x, y)
FX = lambda x, y: (M - x, y)
FY = lambda x, y: (x, M - y)
R2 = lambda x, y: (M - x, M - y)
R1 = lambda x, y: (y, M - x)
R3 = lambda x, y: (M - y, x)
D1 = lambda x, y: (y, x)
D2 = lambda x, y: (M - y, M - x)
G = {'d4': [I, FX, FY, R2, R1, R3, D1, D2], 'v4': [I, FX, FY, R2], 'c4': [I, R1, R2, R3],
     'c2': [I, R2], 'fx': [I, FX], 'd1': [I, D1], 'dd': [I, D1, D2, R2], 'id': [I]}[grp]
orb = {}; orbs = []
for x in range(N):
    for y in range(N):
        if (x, y) in orb: continue
        o = sorted(set(g(x, y) for g in G))
        for p in o: orb[p] = len(orbs)
        orbs.append(o)
V = len(orbs)
w = [len(o) for o in orbs]
bad = [0] * V
edges = set()
for qx in range(N):
    for qy in range(N):
        for dx in range(-7, 8):
            for dy in range(-7, 8):
                if dx == 0 and dy == 0: continue
                px, py = qx + 3 * dx, qy + 3 * dy
                if 0 <= px < N and 0 <= py < N:
                    e = frozenset((orb[(qx, qy)], orb[(qx + dx, qy + dy)], orb[(px, py)]))
                    if len(e) == 1:
                        bad[next(iter(e))] = 1
                    else: edges.add(e)
adj = [[] for _ in range(V)]
for e in edges:
    e = list(e)
    if any(bad[v] for v in e): continue
    if len(e) == 2:
        a, b = e
        adj[a].append((b, b)); adj[b].append((a, a))
    else:
        a, b, c = e
        adj[a].append((b, c)); adj[b].append((a, c)); adj[c].append((a, b))
# drop triples that are supersets of pair edges? harmless to keep
inS = [0] * V; block = [0] * V
for v in range(V):
    if bad[v]: block[v] = 10 ** 6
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
def save(S, name):
    with open(os.path.join(WD, name), 'w') as f:
        for v in S:
            for (x, y) in orbs[v]: f.write("%d %d\n" % (x, y))
size = 0
best = 0; bestS = []
tabu = [0] * V
it = 0; last_imp = 0
t0 = time.process_time(); w0 = time.time()
print("setup done", V, flush=True)
rng = range(V)
while True:
    it += 1
    if it % 256 == 0 and (time.process_time() - t0 > TL or time.time() - w0 > 8 * TL + 5): break
    free = [v for v in rng if not inS[v] and block[v] == 0]
    if free:
        nt = [v for v in free if tabu[v] <= it]
        v = random.choice(nt if nt else free)
        add(v); size += w[v]
        if size > best:
            best = size; bestS = [v for v in rng if inS[v]]; last_imp = it
            save(bestS, "sym_%s_%d.txt" % (grp, seed))
        continue
    if it - last_imp > STALL:
        for v in rng:
            if inS[v]: rem(v)
        for v in bestS: add(v)
        size = best
        k = random.randint(2, max(3, len(bestS) // 10))
        for v in random.sample(bestS, k):
            rem(v); size -= w[v]; tabu[v] = it + random.randint(5, 30)
        last_imp = it
        continue
    ones = [v for v in rng if not inS[v] and block[v] == 1 and tabu[v] <= it]
    if ones:
        v = random.choice(ones)
        for a, b in adj[v]:
            if inS[a] and inS[b]: break
        u = a if random.random() < 0.5 else b
        rem(u); size -= w[u]; tabu[u] = it + random.randint(4, 14)
        add(v); size += w[v]
    else:
        cand = [v for v in rng if not inS[v] and block[v] == 2]
        if not cand: cand = [v for v in rng if not inS[v] and not bad[v]]
        v = random.choice(cand)
        for a, b in adj[v]:
            if inS[a] and inS[b]:
                u = a if random.random() < 0.5 else b
                rem(u); size -= w[u]; tabu[u] = it + random.randint(4, 14)
        add(v); size += w[v]
print(grp, "V", V, "iters", it, "best", best)
bs = set()
for v in bestS: bs.update(orbs[v])
for x in range(N):
    print(''.join('#' if (x, y) in bs else '.' for y in range(N)))
