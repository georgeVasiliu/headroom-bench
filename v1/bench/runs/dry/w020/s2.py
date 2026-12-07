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

def blockers(adj):
    """for each non-edge with exactly one blocking path: return dict edge -> list of (u,v)"""
    cn = [[-1]*N for _ in range(N)]
    for w in range(N):
        nb = list(adj[w])
        for i in range(len(nb)):
            for j in range(i+1, len(nb)):
                cn[nb[i]][nb[j]] = w; cn[nb[j]][nb[i]] = w
    res = {}
    free = []
    for u in range(N):
        Nu = adj[u]
        for v in range(u+1, N):
            if v in Nu: continue
            cnt = 0; path = None
            for a in Nu:
                Na = adj[a]; ca = cn[a]
                for b in adj[v]:
                    if b == a: continue
                    if b in Na:
                        cnt += 1; path = (u, a, b, v)
                    else:
                        c = ca[b]
                        if c != -1 and c != u and c != v:
                            cnt += 1; path = (u, a, c, b, v)
                    if cnt > 1: break
                if cnt > 1: break
            if cnt == 0: free.append((u, v))
            elif cnt == 1:
                for i in range(len(path)-1):
                    x, y = path[i], path[i+1]
                    e = (min(x, y), max(x, y))
                    res.setdefault(e, []).append((u, v))
    return res, free

def main():
    src = sys.argv[1]; T = float(sys.argv[2]); rng = random.Random(int(sys.argv[3]))
    adj = [set() for _ in range(N)]
    for ln in open(os.path.join(W, src)):
        t = ln.split()
        if len(t) == 2:
            u, v = int(t[0]), int(t[1]); adj[u].add(v); adj[v].add(u)
    t0 = time.process_time(); it = 0
    tabu = {}
    while time.process_time()-t0 < T:
        it += 1
        res, free = blockers(adj)
        if it == 1:
            print('edges', nedges(adj), 'free', len(free), 'edges w/ unique-blocked', len(res),
                  'max list', max([len(x) for x in res.values()] or [0]), flush=True)
        for (u, v) in free:
            if can_add(adj, u, v):
                adj[u].add(v); adj[v].add(u)
        improved = False
        items = list(res.items()); rng.shuffle(items)
        for e, lst in items:
            if len(lst) < 2: continue
            x, y = e
            if y not in adj[x]: continue
            adj[x].discard(y); adj[y].discard(x)
            added = []
            rng.shuffle(lst)
            for (u, v) in lst:
                if can_add(adj, u, v):
                    adj[u].add(v); adj[v].add(u); added.append((u, v))
            if len(added) >= 2:
                improved = True
                print('it', it, 'gain ->', nedges(adj), flush=True)
                save(adj, 'ls')
                break
            for (u, v) in added[1:]:
                pass
            # undo
            for (u, v) in added:
                adj[u].discard(v); adj[v].discard(u)
            adj[x].add(y); adj[y].add(x)
        if improved: continue
        # plateau move
        cands = [(e, p) for e, lst in items for p in lst if tabu.get(p, 0) < it]
        if not cands:
            print('no plateau moves'); break
        e, p = rng.choice(cands)
        x, y = e
        if y in adj[x]:
            adj[x].discard(y); adj[y].discard(x)
            if can_add(adj, p[0], p[1]):
                adj[p[0]].add(p[1]); adj[p[1]].add(p[0])
                tabu[e] = it + 30
            else:
                adj[x].add(y); adj[y].add(x)
    print('final', nedges(adj), 'iters', it, flush=True)
    save(adj, 'ls')

main()
