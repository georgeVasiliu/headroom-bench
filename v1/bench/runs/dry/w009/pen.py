import sys, random, time, os
N = 23
WD = os.path.dirname(os.path.abspath(__file__))
TL = float(sys.argv[1]); seed = int(sys.argv[2]); init = sys.argv[3]; K = int(sys.argv[4])
random.seed(seed)
V = N * N
adj = [[] for _ in range(V)]
for qx in range(N):
    for qy in range(N):
        for dx in range(-7, 8):
            for dy in range(-7, 8):
                if dx == 0 and dy == 0: continue
                px, py = qx + 3 * dx, qy + 3 * dy
                if 0 <= px < N and 0 <= py < N:
                    q = qx * N + qy; r = (qx + dx) * N + qy + dy; p = px * N + py
                    adj[q].append((r, p)); adj[r].append((q, p)); adj[p].append((q, r))
inS = [0] * V; cnt = [0] * V
def add(u):
    inS[u] = 1
    for a, b in adj[u]:
        if inS[a]: cnt[b] += 1
        if inS[b]: cnt[a] += 1
def rem(u):
    inS[u] = 0
    for a, b in adj[u]:
        if inS[a]: cnt[b] -= 1
        if inS[b]: cnt[a] -= 1
size = 0; cost = 0
if init != '-':
    for ln in open(os.path.join(WD, init)):
        t = ln.split()
        if t: add(int(t[0]) * N + int(t[1])); size += 1
rng = range(V)
def grow():
    global size, cost
    while size < K:
        m = min(cnt[v] for v in rng if not inS[v])
        v = random.choice([v for v in rng if not inS[v] and cnt[v] == m])
        cost += cnt[v]; add(v); size += 1
grow()
tabu = [0] * V
it = 0; t0 = time.process_time(); mincost = cost; hist = {}
while True:
    it += 1
    if it % 256 == 0 and time.process_time() - t0 > TL: break
    if cost == 0:
        S = [v for v in rng if inS[v]]
        with open(os.path.join(WD, "pen_%d_%d.txt" % (seed, size)), 'w') as f:
            for v in S: f.write("%d %d\n" % (v // N, v % N))
        print("FOUND", size, "it", it, flush=True)
        K = size + 1; grow(); mincost = cost
        continue
    conf = [v for v in rng if inS[v] and cnt[v] > 0 and tabu[v] <= it]
    if not conf: conf = [v for v in rng if inS[v] and cnt[v] > 0]
    if random.random() < 0.7:
        mx = max(cnt[v] for v in conf)
        conf = [v for v in conf if cnt[v] == mx]
    u = random.choice(conf)
    cost -= cnt[u]; rem(u)
    bm = 10 ** 9; bl = []
    for v in rng:
        if not inS[v] and v != u and tabu[v] <= it:
            c = cnt[v]
            if c < bm: bm = c; bl = [v]
            elif c == bm: bl.append(v)
    v = random.choice(bl)
    cost += cnt[v]; add(v)
    tabu[u] = it + random.randint(8, 25)
    tabu[v] = it + random.randint(2, 8)
    if cost < mincost: mincost = cost
    hist[cost] = hist.get(cost, 0) + 1
print("K", K, "iters", it, "mincost", mincost, "hist", sorted(hist.items())[:6])
