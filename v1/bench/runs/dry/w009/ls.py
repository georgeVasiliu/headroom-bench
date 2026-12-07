import sys, random, time, os
N = 23
WD = os.path.dirname(os.path.abspath(__file__))
TL = float(sys.argv[1]); seed = int(sys.argv[2])
init = sys.argv[3] if len(sys.argv) > 3 else None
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
inS = [0] * V; block = [0] * V
def add(u):
    inS[u] = 1
    for a, b in adj[u]:
        if inS[a]:
            if not inS[b]: block[b] += 1
        elif inS[b]: block[a] += 1
def rem(u):
    inS[u] = 0
    for a, b in adj[u]:
        if inS[a]:
            if not inS[b]: block[b] -= 1
        elif inS[b]: block[a] -= 1
def save(S, name):
    with open(os.path.join(WD, name), 'w') as f:
        for v in S: f.write("%d %d\n" % (v // N, v % N))
size = 0
if init:
    for ln in open(os.path.join(WD, init)):
        t = ln.split()
        if t:
            add(int(t[0]) * N + int(t[1])); size += 1
best = size; bestS = [v for v in range(V) if inS[v]]
tabu = [0] * V
it = 0; last_imp = 0
t0 = time.process_time()
rng = range(V)
STALL = 30000
while True:
    it += 1
    if it % 256 == 0 and time.process_time() - t0 > TL: break
    free = [v for v in rng if not inS[v] and block[v] == 0]
    if free:
        # add free vertices; prefer non-tabu
        nt = [v for v in free if tabu[v] <= it]
        v = random.choice(nt if nt else free)
        add(v); size += 1
        if size > best:
            best = size; bestS = [v for v in rng if inS[v]]; last_imp = it
            save(bestS, "best_%d.txt" % seed)
        continue
    if it - last_imp > STALL:
        # restart from best with perturbation
        for v in rng:
            if inS[v]: rem(v)
        for v in bestS: add(v)
        size = best
        k = random.randint(3, 12)
        for v in random.sample(bestS, k):
            rem(v); size -= 1; tabu[v] = it + random.randint(5, 30)
        last_imp = it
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
        cand = [v for v in rng if not inS[v] and block[v] == 2]
        if not cand: cand = [v for v in rng if not inS[v]]
        v = random.choice(cand)
        for a, b in adj[v]:
            if inS[a] and inS[b]:
                u = a if random.random() < 0.5 else b
                rem(u); size -= 1; tabu[u] = it + random.randint(4, 14)
        add(v); size += 1
print("iters", it, "best", best)
bs = set(bestS)
for x in range(N):
    print(''.join('#' if x * N + y in bs else '.' for y in range(N)))
