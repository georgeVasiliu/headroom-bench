import sys, os
from collections import deque
D = os.path.dirname(os.path.abspath(__file__))
DIM = (7, 8, 9)
def nbrs(v):
    out = []
    for k in range(3):
        for d in (1, -1):
            w = list(v); w[k] = (w[k] + d) % DIM[k]; out.append(tuple(w))
    return out
def valid(P):
    pos = {v: i for i, v in enumerate(P)}
    if len(pos) != len(P): return False
    for i, v in enumerate(P):
        nb = nbrs(v)
        if i + 1 < len(P) and P[i + 1] not in nb: return False
        for w in nb:
            j = pos.get(w)
            if j is not None and abs(i - j) != 1: return False
    return True
layers = []
for z in range(8):
    y0 = z % 2; P = []
    for y in range(y0, 8, 2):
        for k in range(1, 7): P.append(((y - k) % 7, y, z))
        if y + 2 < 8: P.append(((y + 1) % 7, y + 1, z))
    assert valid(P), z
    layers.append(P)
allS = set(v for P in layers for v in P)
assert len(allS) == 216
for i in range(8):
    for j in range(i + 1, 8):
        sj = set(layers[j])
        assert not any(w in sj for v in layers[i] for w in nbrs(v)), (i, j)
print('layers ok')
chain = list(layers[0])
for z in range(1, 8):
    Q = layers[z][::-1] if z % 2 == 1 else list(layers[z])
    rest = set(v for zz in range(z + 1, 8) for v in layers[zz])
    best = None
    for t1 in range(0, 16):
        for t2 in range(0, 16):
            P1 = chain[:len(chain) - t1]; Q1 = Q[t2:]
            A = P1[-1]; B = Q1[0]
            S = set(P1) | set(Q1) | rest
            def ok(w):
                if w in S: return False
                return all((u not in S) or u == A or u == B for u in nbrs(w))
            prev = {A: None}; dq = deque([A]); found = False
            while dq and not found:
                u = dq.popleft()
                for w in nbrs(u):
                    if w in prev: continue
                    if w == B:
                        prev[w] = u; found = True; break
                    if ok(w):
                        prev[w] = u; dq.append(w)
            if not found: continue
            mid = []; u = prev[B]
            while u != A: mid.append(u); u = prev[u]
            mid.reverse()
            cand = P1 + mid + Q1
            sc = len(mid) - t1 - t2
            if (best is None or sc > best[0]) and valid(cand):
                best = (sc, cand, t1, t2, len(mid))
    assert best is not None, z
    print('junction', z, best[0], best[2:], flush=True)
    chain = best[1]
assert valid(chain)
print('len', len(chain))
with open(os.path.join(D, 'built.txt'), 'w') as f:
    for v in chain: f.write('%d %d %d\n' % v)
