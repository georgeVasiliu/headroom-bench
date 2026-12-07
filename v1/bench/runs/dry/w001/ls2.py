import sys, random, time
# usage: ls2.py N seconds seed outfile mode [initfile]   mode: letters from T (transpose), C (point reflection), A (anti-transpose), X (mirror x), or '-' none
N = int(sys.argv[1]); TL = float(sys.argv[2]); seed = int(sys.argv[3])
out = sys.argv[4]; mode = sys.argv[5]
init = sys.argv[6] if len(sys.argv) > 6 else None
random.seed(seed)
t0 = time.process_time()
M = N - 1
gens = []
if 'T' in mode: gens.append(lambda p: (p[1], p[0]))
if 'C' in mode: gens.append(lambda p: (M - p[0], M - p[1]))
if 'A' in mode: gens.append(lambda p: (M - p[1], M - p[0]))
if 'X' in mode: gens.append(lambda p: (M - p[0], p[1]))
orb = {}
orbits = []
for x in range(N):
    for y in range(N):
        if (x, y) in orb: continue
        o = len(orbits); mem = [(x, y)]; orb[(x, y)] = o
        k = 0
        while k < len(mem):
            for g in gens:
                q = g(mem[k])
                if q not in orb: orb[q] = o; mem.append(q)
            k += 1
        orbits.append(mem)
n = len(orbits)
wt = [len(m) for m in orbits]
edges = set()
for x in range(N):
    for y in range(N):
        for dx in range(-(N // 3) - 1, N // 3 + 2):
            for dy in range(-(N // 3) - 1, N // 3 + 2):
                if dx == 0 and dy == 0: continue
                x1, y1, x3, y3 = x + dx, y + dy, x + 3 * dx, y + 3 * dy
                if 0 <= x1 < N and 0 <= y1 < N and 0 <= x3 < N and 0 <= y3 < N:
                    edges.add(frozenset((orb[(x, y)], orb[(x1, y1)], orb[(x3, y3)])))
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
if init:
    for ln in open(init):
        t = ln.split()
        if len(t) == 2:
            u = orb[(int(t[0]), int(t[1]))]
            if not inS[u] and cnt[u] == 0: add(u)
def save(S):
    with open(out, 'w') as f:
        for u in S:
            for (x, y) in orbits[u]: f.write("%d %d\n" % (x, y))
best = 0; bestS = []
tabu = [0] * n
it = 0; lastimp = 0
rr = random.randrange; rnd = random.random
lastsave = 0
KICK = 120000
while True:
    it += 1
    if it & 1023 == 0 and time.process_time() - t0 > TL: break
    if it - lastimp > KICK:
        lastimp = it
        cur = [u for u in range(n) if inS[u]]
        for u in random.sample(cur, max(2, len(cur) // 8)): rem(u)
        continue
    v = -1
    for _ in range(60):
        u = rr(n)
        if inS[u]: continue
        c = cnt[u]
        if c == 0: v = u; break
        if c == 1 and tabu[u] < it: v = u; break
        if c == 2 and tabu[u] < it and rnd() < 0.002: v = u; break
    if v < 0: continue
    c = cnt[v]
    if c == 0:
        add(v)
        if size > best:
            best = size; bestS = [u for u in range(n) if inS[u]]; lastimp = it
            if best > lastsave and time.process_time() - t0 > 1.0:
                save(bestS); lastsave = best
        continue
    for a in p2[v]:
        if inS[a]: rem(a); tabu[a] = it + 3 + rr(8)
    blk = [(a, b) for a, b in pairs[v] if inS[a] and inS[b]]
    for a, b in blk:
        if inS[a] and inS[b]:
            r = a if rnd() < 0.5 else b
            rem(r); tabu[r] = it + 3 + rr(8)
    add(v)
save(bestS)
print("mode", mode, "orbits", n, "best", best, "iters", it)
g = [['.'] * N for _ in range(N)]
for u in bestS:
    for (x, y) in orbits[u]: g[x][y] = '#'
for row in g: print(''.join(row))
