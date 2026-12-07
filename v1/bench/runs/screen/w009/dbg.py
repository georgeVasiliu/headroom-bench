import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from collections import deque
from feas import nbrs, valid, mk
L = mk(0, 0)
def joins(P, Q, rest, TM=9):
    out = []
    for t1 in range(0, TM):
        for t2 in range(0, TM):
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
            if valid(P1 + mid + Q1): out.append((len(mid) - t1 - t2, t1, t2, A, mid, B, P[len(P)-t1:], Q[:t2]))
    out.sort(key=lambda t: -t[0])
    return out
for (za, e) in ((2, 'H'), (3, 'L')):
    zb = za + 1
    rest = set(v for zz in range(8) if zz not in (za, zb) for v in L[zz])
    P = L[za] if e == 'H' else L[za][::-1]
    Q = L[zb][::-1] if e == 'H' else L[zb]
    print(za, e, 'ends', P[-1], Q[0])
    for o in joins(P, Q, rest)[:30]: print(o)
