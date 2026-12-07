import sys, time, os, random
import numpy as np

N = 23
HERE = os.path.dirname(os.path.abspath(__file__))
sym = sys.argv[1]           # none | c2 | mx | d2 | d4 | diag | c4
TL = float(sys.argv[2])
seed = int(sys.argv[3])
pert = float(sys.argv[4]) if len(sys.argv) > 4 else 0.05
tmax = int(sys.argv[5]) if len(sys.argv) > 5 else 8
T0 = time.time()
rng = random.Random(seed)
M = N - 1
GROUPS = {
    'none': [lambda x, y: (x, y)],
    'c2': [lambda x, y: (x, y), lambda x, y: (M - x, M - y)],
    'mx': [lambda x, y: (x, y), lambda x, y: (M - x, y)],
    'diag': [lambda x, y: (x, y), lambda x, y: (y, x)],
    'd2': [lambda x, y: (x, y), lambda x, y: (M - x, M - y), lambda x, y: (M - x, y), lambda x, y: (x, M - y)],
    'c4': [lambda x, y: (x, y), lambda x, y: (M - x, M - y), lambda x, y: (y, M - x), lambda x, y: (M - y, x)],
    'dd': [lambda x, y: (x, y), lambda x, y: (M - x, M - y), lambda x, y: (y, x), lambda x, y: (M - y, M - x)],
    'd4': [lambda x, y: (x, y), lambda x, y: (M - x, M - y), lambda x, y: (M - x, y), lambda x, y: (x, M - y),
           lambda x, y: (y, x), lambda x, y: (M - y, M - x), lambda x, y: (M - y, x), lambda x, y: (y, M - x)],
}
orb = {}
members = []
if sym.startswith('p'):
    pa, pb, ps = [int(t) for t in sym[1:].split('_')]
    keys = {}
    for x in range(N):
        for y in range(N):
            k = (x % pa, (y + ps * x) % pb)
            if k not in keys:
                keys[k] = len(members); members.append([])
            orb[(x, y)] = keys[k]; members[keys[k]].append((x, y))
else:
    G = GROUPS[sym]
    for x in range(N):
        for y in range(N):
            if (x, y) in orb:
                continue
            pts = sorted(set(g(x, y) for g in G))
            for p in pts:
                orb[p] = len(members)
            members.append(pts)
V = len(members)
W = np.array([len(m) for m in members], dtype=np.int64)

banned = np.zeros(V, dtype=bool)
edges = set()
trip = set()
for qx in range(N):
    for qy in range(N):
        for px in range(qx % 3, N, 3):
            for py in range(qy % 3, N, 3):
                if px == qx and py == qy:
                    continue
                rx = qx + (px - qx) // 3
                ry = qy + (py - qy) // 3
                s = frozenset((orb[(qx, qy)], orb[(px, py)], orb[(rx, ry)]))
                if len(s) == 1:
                    banned[next(iter(s))] = True
                elif len(s) == 2:
                    edges.add(tuple(sorted(s)))
                else:
                    trip.add(tuple(sorted(s)))
E = [[] for _ in range(V)]
for a, b in edges:
    E[a].append(b); E[b].append(a)
A = [[] for _ in range(V)]
B = [[] for _ in range(V)]
for a, b, d in trip:
    if (a, b) in edges or (a, d) in edges or (b, d) in edges:
        continue
    A[a].append(b); B[a].append(d)
    A[b].append(a); B[b].append(d)
    A[d].append(a); B[d].append(b)
E = [np.array(e, dtype=np.int64) for e in E]
A = [np.array(a, dtype=np.int64) for a in A]
B = [np.array(b, dtype=np.int64) for b in B]
print('sym', sym, 'V', V, 'banned', int(banned.sum()), 'edges', len(edges), 'trip', len(trip), flush=True)

inS = np.zeros(V, dtype=bool)
c = np.zeros(V, dtype=np.int64)
c[banned] = 10 ** 6


def toggle(v, delta):
    a = A[v]; b = B[v]
    if len(a):
        ia = inS[a]; ib = inS[b]
        c[:] += delta * (np.bincount(b[ia], minlength=V) + np.bincount(a[ib], minlength=V))
    c[E[v]] += delta


def add(v):
    toggle(v, 1); inS[v] = True


def rem(v):
    inS[v] = False; toggle(v, -1)


def cur_file_score():
    try:
        return sum(1 for ln in open(os.path.join(HERE, 'solution.txt')) if ln.strip())
    except Exception:
        return 0


def save(sel, sc):
    with open(os.path.join(HERE, 'best_%s_%d.txt' % (sym, seed)), 'w') as f:
        for v in sel:
            for (x, y) in members[v]:
                f.write('%d %d\n' % (x, y))
    if sc > cur_file_score():
        tmp = os.path.join(HERE, 'solution.tmp')
        with open(tmp, 'w') as f:
            for v in sel:
                for (x, y) in members[v]:
                    f.write('%d %d\n' % (x, y))
        os.replace(tmp, os.path.join(HERE, 'solution.txt'))


if len(sys.argv) > 6:
    for ln in open(os.path.join(HERE, sys.argv[6])):
        t = ln.split()
        if t:
            o = orb[(int(t[0]), int(t[1]))]
            if not inS[o]:
                add(o)
    assert int((c[inS] > 0).sum()) == 0

size = int(W[inS].sum())
best = size
tabu = np.zeros(V, dtype=np.int64)
it = 0
last_imp_t = 0.0
while True:
    it += 1
    if (it & 255) == 0 and time.time() - T0 > TL:
        break
    out = ~inS
    free = np.flatnonzero(out & (c == 0))
    if len(free):
        v = int(free[rng.randrange(len(free))])
        add(v); size += int(W[v])
        if size > best:
            best = size; save(np.flatnonzero(inS), best)
            last_imp_t = time.time() - T0
        continue
    k = 1
    if rng.random() < pert:
        k = 2
    cand = np.flatnonzero(out & (c == k) & (tabu <= it))
    if len(cand) == 0:
        cand = np.flatnonzero(out & (c <= 3) & (c > 0))
        if len(cand) == 0:
            cand = np.flatnonzero(out & ~banned)
    v = int(cand[rng.randrange(len(cand))])
    e = E[v]
    for u in e[inS[e]]:
        u = int(u)
        rem(u); size -= int(W[u])
        tabu[u] = it + 3 + rng.randrange(tmax)
    while True:
        a = A[v]; b = B[v]
        if len(a) == 0:
            break
        m = inS[a] & inS[b]
        ca = a[m]
        if len(ca) == 0:
            break
        cb = b[m]
        j = rng.randrange(len(ca))
        u = int(ca[j]) if rng.random() < 0.5 else int(cb[j])
        rem(u); size -= int(W[u])
        tabu[u] = it + 3 + rng.randrange(tmax)
    add(v); size += int(W[v])
    if size > best:
        best = size; save(np.flatnonzero(inS), best)
        last_imp_t = time.time() - T0
print('done', sym, 'seed', seed, 'best', best, 'iters', it, 'last_imp_t', round(last_imp_t, 1), 'final', size)
