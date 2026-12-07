import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from collections import deque
from feas import nbrs, valid, mk
D = os.path.dirname(os.path.abspath(__file__))
L = mk(0, 0)
def joins(P, Q, rest, TM=9):
    out = []
    for t1 in range(0, TM):
        for t2 in range(0, TM):
            if min(t1, t2) > 0: continue
            P1 = P[:len(P) - t1]; Q1 = Q[t2:]
            A = P1[-1]; B = Q1[0]
            S = set(P1) | set(Q1) | rest
            prev = {A: None}; dq = deque([A]); found = False
            while dq and not found:
                u = dq.popleft()
                for w in nbrs(u):
                    if w in prev: continue
                    if w == B:
                        prev[w] = u; found = True; break
                    if w not in S and all((x not in S) or x == A or x == B for x in nbrs(w)):
                        prev[w] = u; dq.append(w)
            if not found: continue
            mid = []; u = prev[B]
            while u != A: mid.append(u); u = prev[u]
            mid.reverse()
            cand = P1 + mid + Q1
            if valid(cand): out.append((len(mid) - t1 - t2, cand))
    out.sort(key=lambda t: -t[0])

    return out[:8]
best = [None]
def rec(chain, z):
    if z == 8:
        if best[0] is None or len(chain) > len(best[0]):
            best[0] = chain; print('found', len(chain), flush=True)
        return
    if best[0] is not None and len(chain) + 27 * (8 - z) - 3 * (8 - z) <= len(best[0]): return
    Q = L[z][::-1] if z % 2 == 1 else list(L[z])
    rest = set(v for zz in range(z + 1, 8) for v in L[zz])
    for sc, cand in joins(chain, Q, rest):
        rec(cand, z + 1)
rec(list(L[0]), 1)
chain = best[0]
assert chain is not None and valid(chain)
with open(os.path.join(D, 'built.txt'), 'w') as f:
    for v in chain: f.write('%d %d %d\n' % v)
