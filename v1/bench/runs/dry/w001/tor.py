import sys, random, time
# usage: tor.py m1 m2 seconds seed outfile    periodic sets: S = {p in grid : (p.x mod m1, p.y mod m2) in T}, T free on the torus
N = 23
m1 = int(sys.argv[1]); m2 = int(sys.argv[2]); TL = float(sys.argv[3]); seed = int(sys.argv[4])
out = sys.argv[5]
random.seed(seed)
t0 = time.process_time()
LIN = m2 > 100
if LIN:
    K = m2 - 100; m2 = 1
n = m1 * m2
orbits = [[] for _ in range(n)]
for x in range(N):
    for y in range(N):
        if LIN: orbits[(x + K * y) % m1].append((x, y))
        else: orbits[(x % m1) * m2 + (y % m2)].append((x, y))
wt = [len(m) for m in orbits]
edges = set()
for bx in range(m1):
    for by in range(m2):
        for dx in range(m1):
            for dy in range(m2):
                if dx == 0 and dy == 0: continue
                e = frozenset((bx * m2 + by, ((bx + dx) % m1) * m2 + (by + dy) % m2, ((bx + 3 * dx) % m1) * m2 + (by + 3 * dy) % m2))
                edges.add(e)
pairs = [[] for _ in range(n)]
p2 = [[] for _ in range(n)]
inS = [False] * n
cnt = [0] * n
for e in edges:
    e = tuple(e)
    if len(e) == 1: cnt[e[0]] = 10 ** 9
    elif len(e) == 2:
        p2[e[0]].append(e[1]); p2[e[1]].append(e[0])
    else:
        a, b, c = e
        pairs[a].append((b, c)); pairs[b].append((a, c)); pairs[c].append((a, b))
size = 0
def add(u):
    global size
    inS[u] = True; size += wt[u]
    for a in p2[u]: cnt[a] += 1
    for a, b in pairs[u]:
        if inS[a]: cnt[b] += 1
        if inS[b]: cnt[a] += 1
def rem(u):
    global size
    inS[u] = False; size -= wt[u]
    for a in p2[u]: cnt[a] -= 1
    for a, b in pairs[u]:
        if inS[a]: cnt[b] -= 1
        if inS[b]: cnt[a] -= 1
def save(S):
    with open(out, 'w') as f:
        for u in S:
            for (x, y) in orbits[u]: f.write("%d %d\n" % (x, y))
best = 0; bestS = []
tabu = [0] * n
it = 0; lastimp = 0
rr = random.randrange; rnd = random.random
KICK = 20000
while True:
    it += 1
    if it & 1023 == 0 and time.process_time() - t0 > TL: break
    if it - lastimp > KICK:
        lastimp = it
        cur = [u for u in range(n) if inS[u]]
        for u in random.sample(cur, max(1, len(cur) // 4)): rem(u)
        continue
    v = -1
    for _ in range(60):
        u = rr(n)
        if inS[u]: continue
        c = cnt[u]
        if c == 0: v = u; break
        if c == 1 and tabu[u] < it: v = u; break
        if c == 2 and tabu[u] < it and rnd() < 0.01: v = u; break
    if v < 0: continue
    c = cnt[v]
    if c == 0:
        add(v)
        if size > best:
            best = size; bestS = [u for u in range(n) if inS[u]]; lastimp = it
        continue
    for a in p2[v]:
        if inS[a]: rem(a); tabu[a] = it + 2 + rr(5)
    blk = [(a, b) for a, b in pairs[v] if inS[a] and inS[b]]
    for a, b in blk:
        if inS[a] and inS[b]:
            r = a if rnd() < 0.5 else b
            rem(r); tabu[r] = it + 2 + rr(5)
    add(v)
save(bestS)
print("m", m1, m2, "best weight", best, "|T|", len(bestS), "iters", it)
g = [['.'] * m2 for _ in range(m1)]
for u in bestS: g[u // m2][u % m2] = '#'
for row in g: print(''.join(row))
