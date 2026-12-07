"""SA for max free set T in Z_m^2 (t, t+e, t+3e, e != 0), then lift to 23x23 grid over all shifts."""
import sys, os, time, random, math

N = 23
HERE = os.path.dirname(os.path.abspath(__file__))
m, m2 = map(int, sys.argv[1].split("x")); seed = int(sys.argv[2]); TL = float(sys.argv[3]); T0 = float(sys.argv[4]); T1 = float(sys.argv[5])
random.seed(seed)
t0 = time.process_time()
rr = random.random; ri = random.randrange

# ---- torus constraints
V = m * m2
cons = set()
for qx in range(m):
    for qy in range(m):
        for dx in range(m):
            for dy in range(m2):
                if dx == 0 and dy == 0: continue
                s = frozenset([qx * m2 + qy, ((qx + dx) % m) * m2 + (qy + dy) % m2, ((qx + 3 * dx) % m) * m2 + (qy + 3 * dy) % m2])
                if len(s) > 1: cons.add(s)
oth = [[] for _ in range(V)]
for s in cons:
    l = list(s)
    if len(l) == 2:
        oth[l[0]].append((l[1], l[1])); oth[l[1]].append((l[0], l[0]))
    else:
        a, b, c = l
        oth[a].append((b, c)); oth[b].append((a, c)); oth[c].append((a, b))
# note: pair constraints stored as (x, x); add/rem below handle by "both in S" logic with a==b
inS = [0] * V; cnt = [0] * V; size = 0
def recount():
    for v in range(V):
        cnt[v] = sum(1 for a, b in oth[v] if inS[a] and inS[b])
def add(v):
    global size
    inS[v] = 1; size += 1
    for a, b in oth[v]:
        if a == b: cnt[a] += 1
        else:
            if inS[a]: cnt[b] += 1
            if inS[b]: cnt[a] += 1
freed = []
def rem(u):
    global size
    inS[u] = 0; size -= 1
    for a, b in oth[u]:
        if a == b:
            cnt[a] -= 1
            if cnt[a] == 0: freed.append(a)
        else:
            if inS[a]:
                cnt[b] -= 1
                if cnt[b] == 0: freed.append(b)
            if inS[b]:
                cnt[a] -= 1
                if cnt[a] == 0: freed.append(a)

order = list(range(V)); random.shuffle(order)
for v in order:
    if cnt[v] == 0: add(v)
best = size; bests = [set(v for v in range(V) if inS[v])]
it = 0; T = T0
KM = 9
pacc = [1.0, 1.0] + [math.exp(-(k - 1) / T) for k in range(2, KM + 2)]
while True:
    it += 1
    if (it & 1023) == 0:
        el = time.process_time() - t0
        if el > TL: break
        T = T0 * (T1 / T0) ** (el / TL)
        pacc = [1.0, 1.0] + [math.exp(-(k - 1) / T) for k in range(2, KM + 2)]
    v = ri(V)
    if inS[v]: continue
    c = cnt[v]
    if c == 0:
        add(v)
    elif c <= KM:
        if c > 1 and rr() >= pacc[c] * 6: continue
        bl = [(a, b) for a, b in oth[v] if inS[a] and inS[b]]
        f = {}
        for a, b in bl:
            f[a] = f.get(a, 0) + 1
            if b != a: f[b] = f.get(b, 0) + 1
        cover = []
        while bl:
            mx = max(f.values())
            cand = [x for x in f if f[x] == mx]
            u = cand[ri(len(cand))]
            cover.append(u)
            nb = []
            for a, b in bl:
                if a == u or b == u:
                    f[a] -= 1
                    if b != a: f[b] -= 1
                else:
                    nb.append((a, b))
            bl = nb
        if rr() < pacc[len(cover)]:
            for u in cover: rem(u)
            add(v)
        else:
            continue
    else:
        continue
    while freed:
        w = freed.pop()
        if not inS[w] and cnt[w] == 0: add(w)
    if size >= best:
        s = set(v for v in range(V) if inS[v])
        if size > best:
            best = size; bests = [s]
            print('torus best', best, 'it', it, 't', round(time.process_time() - t0, 2)); sys.stdout.flush()
        elif len(bests) < 40 and s not in bests and rr() < 0.05:
            bests.append(s)
print('m', m, 'torus best', best, 'distinct kept', len(bests), 'iters', it)
for s in bests[:3]:
    for x in range(m):
        print(''.join('#' if x * m2 + y in s else '.' for y in range(m2)))
    print()
with open(os.path.join(HERE, 'T_%d_%d.txt' % (m, m2)), 'w') as f:
    for s in bests:
        f.write(' '.join(map(str, sorted(s))) + '\n')

# ---- grid lift
GV = N * N
tri_of = [[] for _ in range(GV)]
for qx in range(N):
    for dx in range(-7, 8):
        if not (0 <= qx + 3 * dx < N): continue
        for qy in range(N):
            for dy in range(-7, 8):
                if dx == 0 and dy == 0: continue
                if not (0 <= qy + 3 * dy < N): continue
                a = qx * N + qy; b = (qx + dx) * N + qy + dy; c = (qx + 3 * dx) * N + qy + 3 * dy
                tri_of[a].append((b, c)); tri_of[b].append((a, c)); tri_of[c].append((a, b))

def greedy(first):
    g = [0] * GV; gc = [0] * GV; out = []
    rest = [v for v in range(GV)]
    random.shuffle(first); random.shuffle(rest)
    for v in first + rest:
        if g[v] or gc[v]: continue
        g[v] = 1; out.append(v)
        for a, b in tri_of[v]:
            if g[a]: gc[b] += 1
            if g[b]: gc[a] += 1
    return out

def gbest():
    try:
        return int(open(os.path.join(HERE, 'best_count.txt')).read().strip())
    except Exception:
        return 9

gb = 0; gS = None
reps = 3 if m <= 7 else 1
for s in bests[:12]:
    for sx in range(m):
        for sy in range(m2):
            first = [x * N + y for x in range(N) for y in range(N) if ((x + sx) % m) * m2 + (y + sy) % m2 in s]
            for _ in range(reps):
                o = greedy(first)
                if len(o) > gb:
                    gb = len(o); gS = o
    if time.process_time() - t0 > TL + 12: break
print('m', m, 'lifted grid best', gb)
S = set(gS)
for v in S:
    for a, b in tri_of[v]:
        assert not (a in S and b in S)
with open(os.path.join(HERE, 'lift_%d_%d.txt' % (m, m2)), 'w') as f:
    for v in sorted(S):
        f.write('%d %d\n' % (v // N, v % N))
if gb > gbest():
    with open(os.path.join(HERE, 'solution.txt'), 'w') as f:
        for v in sorted(S):
            f.write('%d %d\n' % (v // N, v % N))
    with open(os.path.join(HERE, 'best_count.txt'), 'w') as f:
        f.write('%d\n' % gb)
