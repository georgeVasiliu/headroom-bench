import sys, time, random, math, os, json
D = os.path.dirname(os.path.abspath(__file__))
N = 33
TL = float(sys.argv[1]); seed = int(sys.argv[2]); T0 = float(sys.argv[3])
mode = sys.argv[4] if len(sys.argv) > 4 else 'gen'
random.seed(seed)
t0 = time.process_time()

def score(p):
    s = set()
    n = len(p)
    for i in range(n):
        pi = p[i]
        for j in range(i + 1, n):
            s.add((j - i) * 100 + p[j] - pi)
    return len(s)

def compress(vals):
    o = sorted(vals)
    r = {v: k + 1 for k, v in enumerate(o)}
    return [r[v] for v in vals]

BESTF = os.path.join(D, 'best.json')
best = (0, None)
if os.path.exists(BESTF):
    best = tuple(json.load(open(BESTF)))

def save(sc, p):
    global best
    if sc > best[0]:
        best = (sc, list(p))
        json.dump(best, open(BESTF, 'w'))
        open(os.path.join(D, 'solution.txt'), 'w').write(' '.join(map(str, p)) + '\n')
        print('new best', sc, time.process_time() - t0, flush=True)

cands = []
if mode == 'gen':
    P = 37
    prim = [g for g in range(2, P) if len({pow(g, k, P) for k in range(36)}) == 36]
    arrs35 = []
    for g in prim:
        # Welch, remove corner: positions 1..35 values g^i
        arrs35.append([pow(g, i, P) for i in range(1, 36)])
    # Golomb: a^i + b^j = 1, i,j in 1..35
    for a in prim:
        loga = {pow(a, i, P): i for i in range(1, 36)}
        for b in prim:
            arr = []
            for j in range(1, 36):
                arr.append(loga[(1 - pow(b, j, P)) % P])
            arrs35.append(arr)
    seen = set()
    for arr in arrs35:
        t = tuple(arr)
        if t in seen: continue
        seen.add(t)
        assert score(compress(arr)) == 35 * 34 // 2
        for x in range(35):
            for y in range(x + 1, 35):
                q = compress([arr[k] for k in range(35) if k != x and k != y])
                sc = score(q)
                cands.append((sc, q))
                if sc > best[0]: save(sc, q)
        if time.process_time() - t0 > TL * 0.4: break
    cands.sort(key=lambda z: -z[0])
    cands = cands[:50]
    json.dump(cands, open(os.path.join(D, 'cands.json'), 'w'))
    print('gen done', time.process_time() - t0, [c[0] for c in cands[:20]], flush=True)
else:
    cands = json.load(open(os.path.join(D, 'cands.json'))) if mode == 'sa' else []

# SA
def sa(p, tend, T):
    Tst = T; tst = time.process_time(); T1 = float(sys.argv[5]) if len(sys.argv) > 5 else T
    p = list(p)
    cnt = [[0] * 70 for _ in range(N)]
    for i in range(N):
        for j in range(i + 1, N):
            cnt[j - i][p[j] - p[i] + 34] += 1
    dist = sum(1 for r in cnt for v in r if v)
    rnd = random.random; rr = random.randrange
    it = 0
    bl = 0
    while True:
        it += 1
        if it & 1023 == 0:
            now = time.process_time()
            if now > tend: break
            T = Tst + (T1 - Tst) * (now - tst) / (tend - tst)
        a = rr(N); b = rr(N)
        if a == b: continue
        pa = p[a]; pb = p[b]
        d = 0
        touched = []
        for k in range(N):
            if k == a or k == b: continue
            pk = p[k]
            if k < a:
                r = cnt[a - k]; o1 = pa - pk + 34; o2 = pb - pk + 34
            else:
                r = cnt[k - a]; o1 = pk - pa + 34; o2 = pk - pb + 34
            r[o1] -= 1
            if r[o1] == 0: d -= 1
            if r[o2] == 0: d += 1
            r[o2] += 1
            if k < b:
                r = cnt[b - k]; o1 = pb - pk + 34; o2 = pa - pk + 34
            else:
                r = cnt[k - b]; o1 = pk - pb + 34; o2 = pk - pa + 34
            r[o1] -= 1
            if r[o1] == 0: d -= 1
            if r[o2] == 0: d += 1
            r[o2] += 1
        # pair a,b
        if a < b:
            r = cnt[b - a]; o1 = pb - pa + 34; o2 = pa - pb + 34
        else:
            r = cnt[a - b]; o1 = pa - pb + 34; o2 = pb - pa + 34
        r[o1] -= 1
        if r[o1] == 0: d -= 1
        if r[o2] == 0: d += 1
        r[o2] += 1
        if d >= 0 or rnd() < math.exp(d / T):
            p[a] = pb; p[b] = pa
            dist += d
            if dist > bl:
                bl = dist
                if dist > best[0]:
                    assert score(p) == dist
                    save(dist, p)
        else:
            # undo
            for k in range(N):
                if k == a or k == b: continue
                pk = p[k]
                if k < a:
                    r = cnt[a - k]; o1 = pa - pk + 34; o2 = pb - pk + 34
                else:
                    r = cnt[k - a]; o1 = pk - pa + 34; o2 = pk - pb + 34
                r[o1] += 1; r[o2] -= 1
                if k < b:
                    r = cnt[b - k]; o1 = pb - pk + 34; o2 = pa - pk + 34
                else:
                    r = cnt[k - b]; o1 = pk - pb + 34; o2 = pk - pa + 34
                r[o1] += 1; r[o2] -= 1
            if a < b:
                r = cnt[b - a]; o1 = pb - pa + 34; o2 = pa - pb + 34
            else:
                r = cnt[a - b]; o1 = pa - pb + 34; o2 = pb - pa + 34
            r[o1] += 1; r[o2] -= 1
    print('final dist', dist, 'bestlocal', bl); return bl, it

nrest = 0
while time.process_time() - t0 < TL - 0.5:
    c = cands[nrest % len(cands)] if cands else (0, random.sample(range(1, N + 1), N))
    seg = min(float(sys.argv[6]) if len(sys.argv) > 6 else 4.0, TL - (time.process_time() - t0))
    bl, it = sa(c[1], time.process_time() + seg, T0)
    print('restart', nrest, 'start', c[0], 'reached', bl, 'iters', it, flush=True)
    nrest += 1
print('BEST', best[0])
