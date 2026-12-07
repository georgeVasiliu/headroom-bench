import sys, os, time, itertools, heapq
N = 33
W = 67
D = os.path.dirname(os.path.abspath(__file__))
TL = float(sys.argv[1])
pt = time.process_time

def score(p):
    s = set()
    add = s.add
    for i in range(N):
        pi = p[i] + i * W
        for j in range(i + 1, N):
            add(j * W + p[j] - pi)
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
        assert sorted(p) == list(range(N))
        gbest = sc
        open(os.path.join(D, 'solution.txt'), 'w').write(' '.join(str(x + 1) for x in p) + '\n')
        open(os.path.join(D, 'best_score.txt'), 'w').write(str(sc))
        print('saved', sc, 't', pt(), flush=True)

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
bases = []
for g in prims:
    pw = [pow(g, i, P) for i in range(36)]
    for c in range(36):
        bases.append([pw[(i + c) % 36] for i in range(36)])
gol = []
for g in prims:
    pw = [pow(g, i, P) for i in range(36)]
    for h in prims:
        lg = {pow(h, j, P): j for j in range(36)}
        gol.append([lg[(1 - pw[i]) % P] for i in range(1, 36)])

hist = {}
top = []  # heap of (score, tuple)
seen = set()
def consider(seq):
    p = collapse(seq)
    sc = score(p)
    hist[sc] = hist.get(sc, 0) + 1
    if sc >= 512:
        t = tuple(p)
        if t not in seen:
            seen.add(t)
            top.append((sc, t))
            save(p, sc)

def near(seq):
    n = len(seq)
    pos = {v: i for i, v in enumerate(seq)}
    sv = sorted(seq)
    s = set([0, 1, 2, n - 1, n - 2, n - 3])
    for v in sv[:3] + sv[-3:]:
        s.add(pos[v])
    return sorted(s)

for seq in gol:
    for a, b in itertools.combinations(range(35), 2):
        consider([v for i, v in enumerate(seq) if i != a and i != b])
print('golomb done t', pt(), sorted(hist.items())[-6:], flush=True)
for seq in bases:
    for dele in itertools.combinations(near(seq), 3):
        consider([v for i, v in enumerate(seq) if i not in dele])
    if pt() > TL * 0.6: print('welch cut'); break
print('welch done t', pt(), sorted(hist.items())[-6:], 'ntop', len(top), flush=True)

# local improvement: remove one point + reinsert anywhere (keeps structure), on top candidates
top.sort(reverse=True)
def reins_neighbors(p):
    for a in range(N):
        q = p[:a] + p[a + 1:]
        q = [v - (v > p[a]) for v in q]
        for c in range(N):
            for r in range(N):
                if c == a and r == p[a]: continue
                yield q[:c] + [r] + q[c:] if False else [v + (v >= r) for v in q[:c]] + [r] + [v + (v >= r) for v in q[c:]]
done = False
for sc, t in top:
    if done: break
    cur = list(t); cs = sc
    improved = True
    while improved and not done:
        improved = False
        for q in reins_neighbors(cur):
            s = score(q)
            if s > cs:
                cs = s; cur = q; improved = True
                save(cur, cs)
                break
            if pt() > TL:
                done = True; break
    print('local from', sc, '->', cs, 't', pt(), flush=True)
