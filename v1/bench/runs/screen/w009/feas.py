import sys, os
from collections import deque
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
def mk(v0, v7):
    layers = []
    for z in range(8):
        y0 = z % 2; P = []
        for y in range(y0, 8, 2):
            seq = [((y - k) % 7, y, z) for k in range(1, 7)]
            if y == 0 and v0: seq = [((1 - k) % 7, 0, z) for k in range(5, -1, -1)]   # gap 2, ends at x=3 .. x=1
            if y == 7 and v7: seq = [((6 + k) % 7, 7, z) for k in range(0, 6)]       # gap 5, x=6,0,1,2,3,4
            P += seq
            if y + 2 < 8: P.append(((y + 1) % 7, y + 1, z))
        if not valid(P): return None
        layers.append(P)
    for i in range(8):
        for j in range(i + 1, 8):
            sj = set(layers[j])
            if any(w in sj for v in layers[i] for w in nbrs(v)): return None
    return layers
def join(P, Q, rest, TM=12):
    best = None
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
            cand = P1 + mid + Q1
            sc = len(mid) - t1 - t2
            if (best is None or sc > best[0]) and valid(cand):
                best = (sc, cand, t1, t2, len(mid))
    return best
if __name__ == '__main__':
    for v0 in (0, 1):
        for v7 in (0, 1):
            L = mk(v0, v7)
            if L is None: print(v0, v7, 'invalid'); continue
            for za in (2, 3):
                zb = za + 1
                rest = set(v for zz in range(8) if zz not in (za, zb) for v in L[zz])
                for ea in 'HL':
                    for eb in 'HL':
                        P = L[za] if ea == 'H' else L[za][::-1]
                        Q = L[zb][::-1] if eb == 'H' else L[zb]
                        b = join(P, Q, rest)
                        print(v0, v7, za, ea, eb, None if b is None else (b[0], b[2:]), flush=True)
