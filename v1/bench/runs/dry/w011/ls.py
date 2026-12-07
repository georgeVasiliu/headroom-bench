import sys, time, os, random
import numpy as np

N = 23
V = N * N
HERE = os.path.dirname(os.path.abspath(__file__))
mode = sys.argv[1]          # empty | product | file:<name>
TL = float(sys.argv[2])
seed = int(sys.argv[3])
pert = float(sys.argv[4]) if len(sys.argv) > 4 else 0.0
T0 = time.time()
rng = random.Random(seed)

# triples (Q, Q+d, Q+3d)
A = [[] for _ in range(V)]
B = [[] for _ in range(V)]
for qx in range(N):
    for qy in range(N):
        for px in range(qx % 3, N, 3):
            for py in range(qy % 3, N, 3):
                if px == qx and py == qy:
                    continue
                rx = qx + (px - qx) // 3
                ry = qy + (py - qy) // 3
                q = qx * N + qy; p = px * N + py; r = rx * N + ry
                A[q].append(p); B[q].append(r)
                A[p].append(q); B[p].append(r)
                A[r].append(q); B[r].append(p)
A = [np.array(a, dtype=np.int64) for a in A]
B = [np.array(b, dtype=np.int64) for b in B]


def best1d(n):
    best = [[]]
    cur = []
    ins = [False] * n
    def ok(x):
        # x is largest; triples (a, a+d, a+3d) with a+3d = x, and (a, a+2d, a+3d)
        d = 1
        while x - 3 * d >= 0:
            a = x - 3 * d
            if ins[a] and (ins[a + d] or ins[a + 2 * d]):
                return False
            d += 1
        return True
    def rec(x):
        if len(cur) + (n - x) <= len(best[0]):
            return
        if x == n:
            best[0] = cur[:]
            return
        if ok(x):
            ins[x] = True; cur.append(x)
            rec(x + 1)
            ins[x] = False; cur.pop()
        rec(x + 1)
    rec(0)
    return best[0]


inS = np.zeros(V, dtype=bool)
c = np.zeros(V, dtype=np.int64)


def toggle(v, delta):
    a = A[v]; b = B[v]
    ia = inS[a]; ib = inS[b]
    c[:] += delta * (np.bincount(b[ia], minlength=V) + np.bincount(a[ib], minlength=V))
    # own count unaffected (c[v] depends on others only)


def add(v):
    toggle(v, 1); inS[v] = True


def rem(v):
    inS[v] = False; toggle(v, -1)


def conflicts(v):
    a = A[v]; b = B[v]
    m = inS[a] & inS[b]
    return a[m], b[m]


if mode == 'product':
    a1 = best1d(N)
    print('1D best', len(a1), a1, 'time', time.time() - T0, flush=True)
    for x in a1:
        for y in a1:
            add(x * N + y)
    assert int((c[inS] > 0).sum()) == 0
elif mode.startswith('file:'):
    for ln in open(os.path.join(HERE, mode[5:])):
        t = ln.split()
        if t:
            add(int(t[0]) * N + int(t[1]))
    assert int((c[inS] > 0).sum()) == 0


def cur_file_score():
    try:
        return sum(1 for ln in open(os.path.join(HERE, 'solution.txt')) if ln.strip())
    except Exception:
        return 0


def save(sel):
    if len(sel) > cur_file_score():
        tmp = os.path.join(HERE, 'solution.tmp')
        with open(tmp, 'w') as f:
            for v in sel:
                f.write('%d %d\n' % (v // N, v % N))
        os.replace(tmp, os.path.join(HERE, 'solution.txt'))


size = int(inS.sum())
best = size
bestset = np.flatnonzero(inS)
save(bestset)
tabu = np.zeros(V, dtype=np.int64)
it = 0
last_imp_t = 0.0
print('start', size, flush=True)
while True:
    it += 1
    if (it & 255) == 0 and time.time() - T0 > TL:
        break
    out = ~inS
    free = np.flatnonzero(out & (c == 0))
    if len(free):
        v = int(free[rng.randrange(len(free))])
        add(v); size += 1
        if size > best:
            best = size; bestset = np.flatnonzero(inS); save(bestset)
            last_imp_t = time.time() - T0
            print('best', best, 'it', it, 't', round(last_imp_t, 1), flush=True)
        continue
    k = 1
    if pert > 0 and rng.random() < pert:
        k = 2
    cand = np.flatnonzero(out & (c == k) & (tabu <= it))
    if len(cand) == 0:
        cand = np.flatnonzero(out & (c <= 2) & (c > 0))
        if len(cand) == 0:
            cand = np.flatnonzero(out)
    v = int(cand[rng.randrange(len(cand))])
    while True:
        ca, cb = conflicts(v)
        if len(ca) == 0:
            break
        j = rng.randrange(len(ca))
        u = int(ca[j]) if rng.random() < 0.5 else int(cb[j])
        rem(u); size -= 1
        tabu[u] = it + 3 + rng.randrange(8)
    add(v); size += 1
print('done best', best, 'iters', it, 'last_imp_t', round(last_imp_t, 1), 'final size', size)
