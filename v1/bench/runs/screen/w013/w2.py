import sys, os, time, itertools
N = 33
W = 80
D = os.path.dirname(os.path.abspath(__file__))
TL = float(sys.argv[1])
pt = time.process_time

def score(p):
    n = len(p)
    s = set()
    add = s.add
    for i in range(n):
        pi = p[i] + i * W
        for j in range(i + 1, n):
            add(j * W + p[j] - pi)
    return len(s)

gbest = int(open(os.path.join(D, 'best_score.txt')).read())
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

def near(seq):
    n = len(seq)
    pos = {v: i for i, v in enumerate(seq)}
    sv = sorted(seq)
    s = set([0, 1, n - 1, n - 2])
    for v in sv[:2] + sv[-2:]:
        s.add(pos[v])
    return sorted(s)

hist = {}
c35 = set(); c34 = set()
for seq in bases:
    nr = near(seq)
    for a in nr:
        q = collapse([v for i, v in enumerate(seq) if i != a])
        if score(q) == 595: c35.add(tuple(q))
    for a, b in itertools.combinations(nr, 2):
        q = collapse([v for i, v in enumerate(seq) if i != a and i != b])
        if score(q) == 561: c34.add(tuple(q))
print('costas35', len(c35), 'costas34', len(c34), 't', pt(), flush=True)
seen = set()
def consider(seq):
    p = collapse(seq)
    t = tuple(p)
    if t in seen: return
    seen.add(t)
    sc = score(p)
    hist[sc] = hist.get(sc, 0) + 1
    save(p, sc)
for q in c34:
    for a in range(34):
        consider([v for i, v in enumerate(q) if i != a])
print('34 done', sorted(hist.items())[-6:], 't', pt(), flush=True)
for q in c35:
    for a, b in itertools.combinations(range(35), 2):
        consider([v for i, v in enumerate(q) if i != a and i != b])
    if pt() > TL: print('cut'); break
print('35 done', sorted(hist.items())[-6:], 't', pt(), flush=True)
