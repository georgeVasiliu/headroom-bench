import sys, time, random, math, os
D = os.path.dirname(os.path.abspath(__file__))
N = 77
T_SA = float(sys.argv[1]) if len(sys.argv) > 1 else 25.0
T_POL = float(sys.argv[2]) if len(sys.argv) > 2 else 6.0
QS = [int(x) for x in sys.argv[3].split(',')] if len(sys.argv) > 3 else [7, 8, 9]
random.seed(int(sys.argv[4]) if len(sys.argv) > 4 else 1)

KNOWN = {57: [0, 1, 3, 13, 32, 36, 43, 52], 73: [0, 1, 3, 7, 15, 31, 36, 54, 63],
         91: [0, 1, 3, 9, 27, 49, 56, 61, 77, 81]}

def is_pds(ds, n):
    s = set()
    for a in ds:
        for b in ds:
            if a != b:
                d = (a - b) % n
                if d in s: return False
                s.add(d)
    return len(s) == n - 1

def find_pds(n, k):
    t0 = time.process_time()
    ds = [0, 1]; used = {1, n - 1}
    def rec(start):
        if len(ds) == k: return True
        if time.process_time() - t0 > 6: return False
        for c in range(start, n):
            nd = []; ok = True
            for a in ds:
                d1 = (c - a) % n; d2 = (a - c) % n
                if d1 in used or d2 in used or d1 in nd or d2 in nd or d1 == d2:
                    ok = False; break
                nd += [d1, d2]
            if ok:
                ds.append(c); used.update(nd)
                if rec(c + 1): return True
                ds.pop(); used.difference_update(nd)
        return False
    return ds[:] if rec(2) else None

def plane(q):
    n = q * q + q + 1
    ds = KNOWN.get(n)
    if ds is None or not is_pds(ds, n):
        print('searching pds', n, flush=True)
        ds = find_pds(n, q + 1)
        if ds is None: return None
    adj = [[] for _ in range(2 * n)]
    for l in range(n):
        for d in ds:
            p = (l + d) % n
            adj[p].append(n + l); adj[n + l].append(p)
    return adj

def edges_of(adj, S):
    inS = set(S); idx = {v: i for i, v in enumerate(sorted(S))}
    return [(idx[u], idx[v]) for u in S for v in adj[u] if v in inS and u < v]

def save(E, name):
    with open(os.path.join(D, name), 'w') as f:
        f.write('\n'.join('%d %d' % e for e in E) + '\n')

def sa(adj, tlim):
    M = len(adj)
    adjs = [set(a) for a in adj]
    best = -1; bestS = None
    t0 = time.process_time()
    rnd = random.random; rr = random.randrange
    while time.process_time() - t0 < tlim:
        tr0 = time.process_time(); tr = min(tlim / 3.0, tlim - (tr0 - t0))
        perm = list(range(M)); random.shuffle(perm)
        S = perm[:N]; O = perm[N:]
        inS = [False] * M
        for v in S: inS[v] = True
        din = [sum(1 for w in adj[v] if inS[w]) for v in range(M)]
        cur = sum(din[v] for v in S) // 2
        T0, T1 = 1.2, 0.12
        it = 0; T = T0; nO = len(O)
        while True:
            if it & 1023 == 0:
                fr = (time.process_time() - tr0) / tr
                if fr >= 1: break
                T = T0 * (T1 / T0) ** fr
            it += 1
            i = rr(N); j = rr(nO)
            a = S[i]; b = O[j]
            d = din[b] - din[a] - (1 if b in adjs[a] else 0)
            if d >= 0 or rnd() < math.exp(d / T):
                S[i] = b; O[j] = a; inS[a] = False; inS[b] = True
                for w in adj[a]: din[w] -= 1
                for w in adj[b]: din[w] += 1
                cur += d
                if cur > best:
                    best = cur; bestS = S[:]
        print('  restart done cur', cur, 'best', best, 'iters', it, flush=True)
    return best, bestS

def polish(E, tlim, tag):
    adj = [set() for _ in range(N)]
    for u, v in E: adj[u].add(v); adj[v].add(u)
    def addable(u, v):
        if v in adj[u]: return False
        uv = {u, v}
        for x in adj[u]:
            ax = adj[x]
            for y in adj[v]:
                if x == y: continue
                if y in ax: return False
                if not (ax & adj[y]) <= uv: return False
        return True
    pairs = [(u, v) for u in range(N) for v in range(u + 1, N)]
    def greedy():
        random.shuffle(pairs); c = 0
        for u, v in pairs:
            if addable(u, v):
                adj[u].add(v); adj[v].add(u); c += 1
        return c
    greedy()
    cnt = sum(len(a) for a in adj) // 2
    best = cnt
    bestE = [(u, v) for u in range(N) for v in adj[u] if u < v]
    t0 = time.process_time()
    while time.process_time() - t0 < tlim:
        el = [(u, v) for u in range(N) for v in adj[u] if u < v]
        k = random.choice([1, 1, 2, 2, 3])
        rem = random.sample(el, k)
        for u, v in rem: adj[u].discard(v); adj[v].discard(u)
        g = greedy()
        if g >= k:
            cnt += g - k
            if cnt > best:
                best = cnt
                bestE = [(u, v) for u in range(N) for v in adj[u] if u < v]
                save(bestE, 'pol_%s.txt' % tag)
        else:
            # revert
            el2 = set((u, v) for u in range(N) for v in adj[u] if u < v)
            keep = set(el)
            for u, v in el2 - keep: adj[u].discard(v); adj[v].discard(u)
            for u, v in keep: adj[u].add(v); adj[v].add(u)
    return best, bestE

res = []
for q in QS:
    adj = plane(q)
    if adj is None:
        print('q', q, 'no plane'); continue
    b, S = sa(adj, T_SA)
    n = q * q + q + 1
    print('q', q, 'best induced', b, 'points', sum(1 for v in S if v < n), flush=True)
    E = edges_of(adj, S)
    save(E, 'sub_q%d.txt' % q)
    res.append((b, q, E))
res.sort(reverse=True)
for b, q, E in res[:2]:
    pb, pE = polish(E, T_POL, 'q%d' % q)
    save(pE, 'pol_q%d.txt' % q)
    print('q', q, 'polished', pb, flush=True)
