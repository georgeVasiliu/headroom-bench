import sys, random, math, time, os
W = os.path.dirname(os.path.abspath(__file__))
N = 77

def diffset(q):
    m = q*q+q+1
    k = q+1
    used = [False]*m
    S = [0, 1]
    used[1] = used[m-1] = True
    def rec(start):
        if len(S) == k:
            return True
        for x in range(start, m):
            ds = []
            ok = True
            for s in S:
                d1 = (x-s) % m; d2 = (s-x) % m
                if used[d1] or used[d2] or d1 == d2:
                    ok = False; break
                ds.append(d1); ds.append(d2)
            if ok and len(set(ds)) == len(ds):
                for d in ds: used[d] = True
                S.append(x)
                if rec(x+1): return True
                S.pop()
                for d in ds: used[d] = False
        return False
    assert rec(2)
    return S, m

def plane(q):
    D, m = diffset(q)
    adj = [[] for _ in range(2*m)]
    for l in range(m):
        for d in D:
            p = (l+d) % m
            adj[p].append(m+l); adj[m+l].append(p)
    return adj

def valid(adjs):
    n = len(adjs)
    cn = [[-1]*n for _ in range(n)]
    for w in range(n):
        nb = sorted(adjs[w])
        for i in range(len(nb)):
            for j in range(i+1, len(nb)):
                a, b = nb[i], nb[j]
                if cn[a][b] != -1: return False
                cn[a][b] = cn[b][a] = w
    for a in range(n):
        for b in adjs[a]:
            if a < b:
                for w in range(n):
                    if w == a or w == b: continue
                    x = cn[a][w]
                    if x == -1 or x == b: continue
                    y = cn[b][w]
                    if y == -1 or y == a or y == x: continue
                    return False
    return True

def can_add(adj, u, v):
    if v in adj[u]: return False
    Nu = adj[u]; Nv = adj[v]
    # length-3 path u-a-b-v
    for a in Nu:
        if a == v: continue
        Na = adj[a]
        for b in Nv:
            if b == u or b == a: continue
            if b in Na: return False
            # length-4 path u-a-c-b-v
            for c in Na:
                if c != u and c != v and c in adj[b]: return False
    return True

def augment(adj, rng):
    pairs = [(u, v) for u in range(N) for v in range(u+1, N)]
    rng.shuffle(pairs)
    for u, v in pairs:
        if can_add(adj, u, v):
            adj[u].add(v); adj[v].add(u)

def nedges(adj): return sum(len(a) for a in adj)//2

def save(adj, tag):
    e = nedges(adj)
    bf = os.path.join(W, 'best.txt')
    best = int(open(bf).read()) if os.path.exists(bf) else 76
    txt = ''.join('%d %d\n' % (u, v) for u in range(N) for v in sorted(adj[u]) if u < v)
    open(os.path.join(W, 'cand_%s.txt' % tag), 'w').write(txt)
    if e > best and valid(adj):
        open(os.path.join(W, 'solution.txt'), 'w').write(txt)
        open(bf, 'w').write(str(e))
        print('NEW BEST', e, tag, flush=True)

def sa(G, T, rng, T0=1.5, T1=0.05):
    n = len(G)
    Gs = [set(a) for a in G]
    verts = list(range(n)); rng.shuffle(verts)
    ins = verts[:N]; outs = verts[N:]
    inS = [False]*n
    for v in ins: inS[v] = True
    dS = [sum(1 for w in G[v] if inS[w]) for v in range(n)]
    cur = sum(dS[v] for v in ins)//2
    best = cur; bestset = list(ins)
    t0 = time.process_time(); it = 0; temp = T0
    while True:
        it += 1
        if it % 2000 == 0:
            f = (time.process_time()-t0)/T
            if f >= 1: break
            temp = T0*(T1/T0)**f
        i = rng.randrange(N); j = rng.randrange(n-N)
        u = ins[i]; v = outs[j]
        d = dS[v] - dS[u] - (1 if v in Gs[u] else 0)
        if d >= 0 or rng.random() < math.exp(d/temp):
            ins[i] = v; outs[j] = u
            inS[u] = False; inS[v] = True
            for w in G[u]: dS[w] -= 1
            for w in G[v]: dS[w] += 1
            cur += d
            if cur > best:
                best = cur; bestset = list(ins)
    return best, bestset

def main():
    qs = [int(x) for x in sys.argv[1].split(',')]
    T = float(sys.argv[2]); seed = int(sys.argv[3])
    rng = random.Random(seed)
    for q in qs:
        G = plane(q)
        b, S = sa(G, T, rng)
        idx = {v: i for i, v in enumerate(S)}
        adj = [set() for _ in range(N)]
        for v in S:
            for w in G[v]:
                if w in idx: adj[idx[v]].add(idx[w])
        print('q', q, 'induced', b, flush=True)
        augment(adj, rng)
        print('q', q, 'augmented', nedges(adj), flush=True)
        save(adj, 'q%d' % q)

main()
