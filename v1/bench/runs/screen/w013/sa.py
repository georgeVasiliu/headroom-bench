import sys, os, time, random, math
N = 33
W = 67
D = os.path.dirname(os.path.abspath(__file__))
TL = float(sys.argv[1]); NST = int(sys.argv[2]); T0 = float(sys.argv[3]); T1 = float(sys.argv[4])
seed = int(sys.argv[5]) if len(sys.argv) > 5 else 1
random.seed(seed)
pt = time.process_time

def score(p):
    s = set()
    for i in range(N):
        pi = p[i]
        for j in range(i + 1, N):
            s.add((j - i) * W + p[j] - pi)
    return len(s)

def bestfile():
    try:
        return int(open(os.path.join(D, 'best_score.txt')).read())
    except Exception:
        return 0
gbest = bestfile()

def save(p, sc):
    global gbest
    if sc > gbest:
        gbest = sc
        open(os.path.join(D, 'solution.txt'), 'w').write(' '.join(str(x + 1) for x in p) + '\n')
        open(os.path.join(D, 'best_score.txt'), 'w').write(str(sc))
        print('saved', sc, flush=True)

def collapse(seq):
    r = sorted(seq)
    m = {v: i for i, v in enumerate(r)}
    return [m[v] for v in seq]

P = 37
def is_prim(g):
    x = 1
    for k in range(1, 36):
        x = x * g % P
        if x == 1:
            return False
    return True
prims = [g for g in range(2, P) if is_prim(g)]
cands = []
for g in prims:
    pw = [pow(g, i, P) for i in range(36)]
    for c in range(36):
        seq = [pw[(i + c) % 36] for i in range(36)]
        for t in range(4):
            cands.append(collapse(seq[t:t + 33]))
    # Golomb
    for h in prims:
        lg = {pow(h, j, P): j for j in range(36)}
        seq = [lg[(1 - pw[i]) % P] for i in range(1, 36)]
        for t in range(3):
            cands.append(collapse(seq[t:t + 33]))
        # also remove one column and one row extreme handled by collapse of interior removal
        for k in range(0, 35, 1):
            s2 = seq[:k] + seq[k + 1:]
            cands.append(collapse(s2[:33])); cands.append(collapse(s2[1:]))
scored = sorted(((score(p), p) for p in cands), key=lambda x: -x[0])
seen = set(); starts = []
for sc, p in scored:
    if tuple(p) in seen: continue
    seen.add(tuple(p)); starts.append((sc, p))
print('ncands', len(starts), 'top', [s for s, _ in starts[:15]], 't', pt(), flush=True)
save(starts[0][1], starts[0][0])
if os.path.exists(os.path.join(D, 'solution.txt')) and len(sys.argv) > 6:
    cur = [int(x) - 1 for x in open(os.path.join(D, 'solution.txt')).read().split()]
    starts = [(score(cur), cur)] * NST

def sa(p, tl):
    p = p[:]
    cnt = [0] * (34 * W + 40)
    off = 33
    dist = 0
    for i in range(N):
        for j in range(i + 1, N):
            x = (j - i) * W + p[j] - p[i] + off
            if cnt[x] == 0: dist += 1
            cnt[x] += 1
    best = dist; bp = p[:]
    t0 = pt(); it = 0; T = T0
    rr = random.randrange; rnd = random.random; ex = math.exp
    while True:
        if it & 255 == 0:
            el = pt() - t0
            if el > tl: break
            T = T0 * (T1 / T0) ** (el / tl)
        it += 1
        a = rr(N); b = rr(N)
        if a == b: continue
        if a > b: a, b = b, a
        pa = p[a]; pb = p[b]
        nd = dist
        # remove
        for k in range(N):
            if k == a or k == b: continue
            pk = p[k]
            x = ((k - a) * W + pk - pa if k > a else (a - k) * W + pa - pk) + off
            c = cnt[x] - 1; cnt[x] = c
            if c == 0: nd -= 1
            x = ((k - b) * W + pk - pb if k > b else (b - k) * W + pb - pk) + off
            c = cnt[x] - 1; cnt[x] = c
            if c == 0: nd -= 1
        x = (b - a) * W + pb - pa + off
        c = cnt[x] - 1; cnt[x] = c
        if c == 0: nd -= 1
        for k in range(N):
            if k == a or k == b: continue
            pk = p[k]
            x = ((k - a) * W + pk - pb if k > a else (a - k) * W + pb - pk) + off
            c = cnt[x]; cnt[x] = c + 1
            if c == 0: nd += 1
            x = ((k - b) * W + pk - pa if k > b else (b - k) * W + pa - pk) + off
            c = cnt[x]; cnt[x] = c + 1
            if c == 0: nd += 1
        x = (b - a) * W + pa - pb + off
        c = cnt[x]; cnt[x] = c + 1
        if c == 0: nd += 1
        if nd >= dist or rnd() < ex((nd - dist) / T):
            p[a] = pb; p[b] = pa; dist = nd
            if dist > best:
                best = dist; bp = p[:]
                save(bp, best)
        else:
            # revert counts
            for k in range(N):
                if k == a or k == b: continue
                pk = p[k]
                cnt[((k - a) * W + pk - pb if k > a else (a - k) * W + pb - pk) + off] -= 1
                cnt[((k - b) * W + pk - pa if k > b else (b - k) * W + pa - pk) + off] -= 1
                cnt[((k - a) * W + pk - pa if k > a else (a - k) * W + pa - pk) + off] += 1
                cnt[((k - b) * W + pk - pb if k > b else (b - k) * W + pb - pk) + off] += 1
            cnt[(b - a) * W + pa - pb + off] -= 1
            cnt[(b - a) * W + pb - pa + off] += 1
    return best, bp, it

per = (TL - pt()) / NST
for i in range(NST):
    s0, p0 = starts[i]
    b, bp, it = sa(p0, per)
    assert score(bp) == b
    print('start', s0, 'best', b, 'iters', it, flush=True)
