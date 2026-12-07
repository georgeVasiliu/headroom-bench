import sys, time, random, os, json, itertools
D = os.path.dirname(os.path.abspath(__file__))
N = 33
TL = float(sys.argv[1]); seed = int(sys.argv[2])
KMIN = int(sys.argv[3]); KMAX = int(sys.argv[4])
dogen = int(sys.argv[5]) if len(sys.argv) > 5 else 0
random.seed(seed)
t0 = time.process_time()

def score(p):
    s = set()
    for i in range(N):
        pi = p[i]
        for j in range(i + 1, N):
            s.add((j - i) * 100 + p[j] - pi)
    return len(s)

BESTF = os.path.join(D, 'best.json')
best = (0, None)
if os.path.exists(BESTF):
    best = tuple(json.load(open(BESTF)))

def save(sc, p):
    global best
    if sc > best[0]:
        assert sorted(p) == list(range(1, N + 1)) and score(p) == sc
        best = (sc, list(p))
        json.dump(best, open(BESTF, 'w'))
        open(os.path.join(D, 'solution.txt'), 'w').write(' '.join(map(str, p)) + '\n')
        print('new best', sc, round(time.process_time() - t0, 2), flush=True)

def fill(p, free, bound):
    """p: list with p[c] fixed for c not in free. Re-fill free columns with the free values.
    Find arrangement != original with lost < bound (minimal). Returns (lost, arrangement) or None."""
    fixed = [(c, p[c]) for c in range(N) if c not in free]
    vs = {}
    lost0 = 0
    for a in range(len(fixed)):
        ca, va = fixed[a]
        for b in range(a + 1, len(fixed)):
            cb, vb = fixed[b]
            key = (cb - ca) * 100 + vb - va
            if key in vs: lost0 += 1; vs[key] += 1
            else: vs[key] = 1
    cols = list(free)
    random.shuffle(cols)
    vals = [p[c] for c in cols]
    orig = list(vals)
    k = len(cols)
    res = [bound, None]
    pts = list(fixed)
    used = [False] * k
    cur = [0] * k
    def rec(d, lost, same):
        if d == k:
            if same: return
            if lost < res[0]:
                res[0] = lost; res[1] = list(cur)
            return
        c = cols[d]
        order = list(range(k)); random.shuffle(order)
        for vi in order:
            if used[vi]: continue
            v = vals[vi]
            added = []
            l = lost
            ok = True
            for (cc, vv) in pts:
                key = (c - cc) * 100 + v - vv if c > cc else (cc - c) * 100 + vv - v
                if key in vs:
                    l += 1
                    if l >= res[0]: ok = False; break
                    vs[key] += 1
                else:
                    vs[key] = 1
                added.append(key)
            if ok:
                used[vi] = True; cur[d] = v; pts.append((c, v))
                rec(d + 1, l, same and v == orig[d])
                pts.pop(); used[vi] = False
            for key in added:
                if vs[key] == 1: del vs[key]
                else: vs[key] -= 1
    rec(0, lost0, True)
    if res[1] is None: return None
    q = list(p)
    for c, v in zip(cols, res[1]): q[c] = v
    return res[0], q

pool = []
if dogen:
    # Welch windows
    for P in (37, 41, 43):
        prim = [g for g in range(2, P) if len({pow(g, k, P) for k in range(P - 1)}) == P - 1]
        combos = [(g, c, r) for g in prim for c in range(P - 1) for r in range(1, P - N + 1)]
        random.shuffle(combos)
        tlim = {37: 12, 41: 20, 43: 26}[P]
        for g, c, r in combos:
            if time.process_time() - t0 > tlim: break
            p = [0] * N; freec = []; usedv = set()
            for i in range(N):
                v = pow(g, c + i, P) - r + 1
                if 1 <= v <= N: p[i] = v; usedv.add(v)
                else: freec.append(i)
            if len(freec) > 7: continue
            fv = [v for v in range(1, N + 1) if v not in usedv]
            for i, v in zip(freec, fv): p[i] = v
            cur = N * (N - 1) // 2 - score(p)
            r2 = fill(p, freec, cur) if len(freec) > 1 else None
            if r2: cur, p = r2
            sc = N * (N - 1) // 2 - cur
            pool.append((sc, p, P))
            save(sc, p)
    pool.sort(key=lambda z: -z[0])
    print('gen', round(time.process_time() - t0, 2), [(z[0], z[2]) for z in pool[:15]], flush=True)
    json.dump(pool[:40], open(os.path.join(D, 'pool.json'), 'w'))
elif os.path.exists(os.path.join(D, 'pool.json')):
    pool = json.load(open(os.path.join(D, 'pool.json')))
if dogen == 0 and len(sys.argv) > 6:
    GT = float(sys.argv[6])
    P = 37
    prim = [g for g in range(2, P) if len({pow(g, k, P) for k in range(P - 1)}) == P - 1]
    combos = [(a, b, c, r) for a in prim for b in prim for c in range(0, 3) for r in range(0, 3)]
    random.shuffle(combos)
    newp = []
    for a, b, c, r in combos:
        if time.process_time() - t0 > GT: break
        loga = {pow(a, i, P): i for i in range(1, 36)}
        arr = [loga[(1 - pow(b, j, P)) % P] for j in range(1, 36)]
        p = [0] * N; freec = []; usedv = set()
        for i in range(N):
            v = arr[c + i] - r
            if 1 <= v <= N: p[i] = v; usedv.add(v)
            else: freec.append(i)
        fv = [v for v in range(1, N + 1) if v not in usedv]
        for i, v in zip(freec, fv): p[i] = v
        cur = N * (N - 1) // 2 - score(p)
        r2 = fill(p, freec, cur) if len(freec) > 1 else None
        if r2: cur, p = r2
        sc = N * (N - 1) // 2 - cur
        newp.append((sc, p, 0))
        save(sc, p)
    newp.sort(key=lambda z: -z[0])
    print('golomb gen', len(newp), round(time.process_time() - t0, 2), [z[0] for z in newp[:15]], flush=True)
    pool = sorted(newp[:3] + [tuple(z) for z in pool[:3]], key=lambda z: -z[0])

def colliders(p):
    m = {}
    for i in range(N):
        for j in range(i + 1, N):
            m.setdefault((j - i) * 100 + p[j] - p[i], []).append((i, j))
    s = []
    for k, l in m.items():
        if len(l) > 1:
            for i, j in l: s.append(i); s.append(j)
    return s

def lns(p, tend):
    T = N * (N - 1) // 2
    lost = T - score(p)
    steps = 0; coll = colliders(p)
    while time.process_time() < tend and lost > 0:
        steps += 1
        k = random.randint(KMIN, KMAX)
        free = set()
        nc = random.randint(1, min(k, 3))
        while len(free) < nc and coll:
            free.add(random.choice(coll))
        while len(free) < k:
            free.add(random.randrange(N))
        r = fill(p, free, lost + 1)
        if r:
            if r[0] < lost:
                print('  lns', T - r[0], 'step', steps, round(time.process_time() - t0, 2), flush=True)
            lost, p = r
            coll = colliders(p)
            save(T - lost, p)
    return lost, p, steps

starts = [z[1] for z in pool[:6]] if pool else []
if best[1] and not starts: starts = [best[1]]
remaining = TL - (time.process_time() - t0)
# stage 1: short runs on each start, stage 2: continue best
res = []
per = remaining * 0.5 / max(1, len(starts))
for s in starts:
    lost, p, steps = lns(s, time.process_time() + per)
    print('start run ->', 528 - lost, 'steps', steps, flush=True)
    res.append((lost, p))
res.sort(key=lambda z: z[0])
json.dump([(528 - l, p, 0) for l, p in res], open(os.path.join(D, 'pool.json'), 'w'))
lost, p, steps = lns(res[0][1], t0 + TL - 0.3)
print('final ->', 528 - lost, 'steps', steps)
res[0] = (lost, p); res.sort(key=lambda z: z[0])
json.dump([(528 - l, p, 0) for l, p in res], open(os.path.join(D, 'pool.json'), 'w'))
print('BEST', best[0])
