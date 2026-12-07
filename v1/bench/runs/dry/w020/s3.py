import sys, random, time, os
W = os.path.dirname(os.path.abspath(__file__))
N = 77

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
    Nv = adj[v]
    for a in adj[u]:
        if a == v: continue
        Na = adj[a]
        for b in Nv:
            if b == u or b == a: continue
            if b in Na: return False
            for c in Na:
                if c != u and c != v and c in adj[b]: return False
    return True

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

def main():
    src = sys.argv[1]; T = float(sys.argv[2]); rng = random.Random(int(sys.argv[3]))
    adj = [set() for _ in range(N)]
    for ln in open(os.path.join(W, src)):
        t = ln.split()
        if len(t) == 2:
            u, v = int(t[0]), int(t[1]); adj[u].add(v); adj[v].add(u)
    cur = nedges(adj); best = cur
    allpairs = [(u, v) for u in range(N) for v in range(u+1, N)]
    t0 = time.process_time(); it = 0; hist = {}
    while time.process_time()-t0 < T:
        it += 1
        back = [set(a) for a in adj]
        k = rng.choice([1, 2, 2, 3])
        v0 = rng.randrange(N)
        ruin = [v0]
        # ruin nearby vertices
        near = list(adj[v0]) + [w for a in adj[v0] for w in adj[a] if w != v0]
        rng.shuffle(near)
        ruin += near[:k-1]
        removed = set()
        for r in ruin:
            for w in list(adj[r]):
                if rng.random() < 0.8:
                    adj[r].discard(w); adj[w].discard(r); removed.add((min(r, w), max(r, w)))
        rs = set(ruin)
        # first try pairs touching ruined vertices (random order), then everything
        p1 = [(u, v) for u in ruin for v in range(N) if v != u]
        rng.shuffle(p1)
        for u, v in p1:
            if can_add(adj, u, v):
                adj[u].add(v); adj[v].add(u)
        rng.shuffle(allpairs)
        for u, v in allpairs:
            if can_add(adj, u, v):
                adj[u].add(v); adj[v].add(u)
        e = nedges(adj)
        hist[e-cur] = hist.get(e-cur, 0)+1
        if e >= cur:
            cur = e
            if e > best:
                best = e; print('it', it, 'best', best, flush=True); save(adj, 'rr')
        else:
            adj = back
    print('final', cur, 'best', best, 'iters', it, sorted(hist.items()), flush=True)

main()
