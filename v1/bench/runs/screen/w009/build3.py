import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from collections import deque
from feas import nbrs, valid
D = os.path.dirname(os.path.abspath(__file__))
NB = {}
for x in range(7):
    for y in range(8):
        for z in range(9): NB[(x, y, z)] = nbrs((x, y, z))
cols = []
for y in range(8):
    P = []
    for z in range(y % 2, 8, 2):
        P += [((z - k) % 7, y, z) for k in range(1, 7)]
        if z + 2 < 8: P.append(((z + 1) % 7, y, z + 1))
    assert valid(P), y
    cols.append(P)
allv = [v for P in cols for v in P]
assert len(set(allv)) == 216
for i in range(8):
    for j in range(i + 1, 8):
        sj = set(cols[j]); assert not any(w in sj for v in cols[i] for w in NB[v]), (i, j)
print('cols ok', flush=True)
def joins(P, Q, rest, TM=14):
    out = []
    for t1 in range(0, TM):
        for t2 in range(0, TM):
            P1 = P[:len(P) - t1]; Q1 = Q[t2:]
            A = P1[-1]; B = Q1[0]
            S = set(P1) | set(Q1) | rest
            prev = {A: None}; dq = deque([A]); found = False
            while dq and not found:
                u = dq.popleft()
                for w in NB[u]:
                    if w in prev: continue
                    if w == B:
                        prev[w] = u; found = True; break
                    if w not in S and all((x not in S) or x == A or x == B for x in NB[w]):
                        prev[w] = u; dq.append(w)
            if not found: continue
            mid = []; u = prev[B]
            while u != A: mid.append(u); u = prev[u]
            mid.reverse()
            cand = P1 + mid + Q1
            if valid(cand): out.append(cand)
    return out
bestall = None
for flip in (0, 1):
    beam = [cols[0][::-1] if flip else list(cols[0])]
    for y in range(1, 8):
        Q = cols[y][::-1] if (y + flip) % 2 == 1 else list(cols[y])
        rest = set(v for yy in range(y + 1, 8) for v in cols[yy])
        nxt = {}
        for ch in beam:
            for cand in joins(ch, Q, rest): nxt[tuple(cand)] = len(cand)
        beam = [list(c) for c in sorted(nxt, key=lambda c: -nxt[c])[:40]]
        print(flip, y, len(nxt), [len(c) for c in beam[:5]], flush=True)
        if not beam: break
    if beam and (bestall is None or len(beam[0]) > len(bestall)): bestall = beam[0]
    if bestall:
        with open(os.path.join(D, 'built.txt'), 'w') as f:
            for v in bestall: f.write('%d %d %d\n' % v)
print('best', None if bestall is None else len(bestall))
