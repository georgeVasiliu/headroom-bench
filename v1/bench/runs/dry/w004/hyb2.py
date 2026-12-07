import sys, os, time, random, math
N = 23; V = N * N
HERE = os.path.dirname(os.path.abspath(__file__))
seed = int(sys.argv[1]); TL = float(sys.argv[2]); PER = float(sys.argv[3]); TEMP = float(sys.argv[4])
random.seed(seed)
t0 = time.process_time()
rr = random.random; ri = random.randrange
tri_of = [[] for _ in range(V)]
for qx in range(N):
    for dx in range(-7, 8):
        if not (0 <= qx + 3 * dx < N): continue
        for qy in range(N):
            for dy in range(-7, 8):
                if dx == 0 and dy == 0: continue
                if not (0 <= qy + 3 * dy < N): continue
                a = qx * N + qy; b = (qx + dx) * N + qy + dy; c = (qx + 3 * dx) * N + qy + 3 * dy
                tri_of[a].append((b, c)); tri_of[b].append((a, c)); tri_of[c].append((a, b))
Ts = []
for fn in ('T_7.txt', 'T_7_7.txt'):
    p = os.path.join(HERE, fn)
    if os.path.exists(p):
        for ln in open(p):
            s = frozenset(map(int, ln.split()))
            if len(s) == 13 and s not in Ts: Ts.append(s)

inS = [0] * V; cnt = [0] * V; size = 0
def add(v):
    global size
    inS[v] = 1; size += 1
    for a, b in tri_of[v]:
        if inS[a]: cnt[b] += 1
        if inS[b]: cnt[a] += 1
freed = []
def rem(u):
    global size
    inS[u] = 0; size -= 1
    for a, b in tri_of[u]:
        if inS[a]:
            cnt[b] -= 1
            if cnt[b] == 0: freed.append(b)
        if inS[b]:
            cnt[a] -= 1
            if cnt[a] == 0: freed.append(a)
def gbest():
    try: return int(open(os.path.join(HERE, 'best_count.txt')).read().strip())
    except Exception: return 9
def save(S):
    for v in S:
        for a, b in tri_of[v]:
            assert not (a in S and b in S)
    if len(S) > gbest():
        with open(os.path.join(HERE, 'solution.txt'), 'w') as f:
            for v in sorted(S): f.write('%d %d\n' % (v // N, v % N))
        with open(os.path.join(HERE, 'best_count.txt'), 'w') as f: f.write('%d\n' % len(S))

pacc = [1.0, 1.0] + [math.exp(-(k - 1) / TEMP) for k in range(2, 14)]
allv = list(range(V))
gb = 0; hist = {}; nst = 0; nsa = 0
while time.process_time() - t0 < TL:
    nst += 1
    s = Ts[ri(len(Ts))]
    while True:
        a, b, c, d = [ri(7) for _ in range(4)]
        if (a * d - b * c) % 7: break
    s2 = set((((a * (t // 7) + b * (t % 7)) % 7), ((c * (t // 7) + d * (t % 7)) % 7)) for t in s)
    sx = ri(7); sy = ri(7)
    first = [x * N + y for x in range(N) for y in range(N) if ((x + sx) % 7, (y + sy) % 7) in s2]
    random.shuffle(first); random.shuffle(allv)
    for v in range(V): inS[v] = 0; cnt[v] = 0
    size = 0; del freed[:]
    for v in first + allv:
        if not inS[v] and cnt[v] == 0: add(v)
    best = size
    if size < int(sys.argv[5]): continue
    nsa += 1
    if best > gb:
        gb = best; save(set(v for v in range(V) if inS[v]))
    ts = time.process_time(); it = 0
    while True:
        it += 1
        if (it & 4095) == 0 and time.process_time() - ts > PER: break
        v = ri(V)
        if inS[v]: continue
        c = cnt[v]
        if c == 0:
            add(v)
        elif c == 1:
            for a, b in tri_of[v]:
                if inS[a] and inS[b]: break
            rem(a if rr() < 0.5 else b)
            add(v)
        elif c <= 9:
            if rr() >= pacc[c] * 8: continue
            bl = [(a, b) for a, b in tri_of[v] if inS[a] and inS[b]]
            f = {}
            for a, b in bl:
                f[a] = f.get(a, 0) + 1; f[b] = f.get(b, 0) + 1
            cover = []
            while bl:
                mx = max(f.values())
                cand = [x for x in f if f[x] == mx]
                u = cand[ri(len(cand))]
                cover.append(u)
                nb = []
                for a, b in bl:
                    if a == u or b == u:
                        f[a] -= 1; f[b] -= 1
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
        if size > best:
            best = size
            if best > gb:
                gb = best; save(set(v for v in range(V) if inS[v]))
                print('new best', gb, 'start', nst, 't', round(time.process_time() - t0, 1)); sys.stdout.flush()
    hist[best] = hist.get(best, 0) + 1
print('starts', nst, 'sa runs', nsa, 'hist', sorted(hist.items()))
