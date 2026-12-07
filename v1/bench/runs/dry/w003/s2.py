import sys, time, random, os
D = os.path.dirname(os.path.abspath(__file__))
N = 77
src = sys.argv[1]; TL = float(sys.argv[2]); random.seed(int(sys.argv[3]))
adj = [set() for _ in range(N)]
for ln in open(os.path.join(D, src)):
    t = ln.split()
    if t:
        u, v = int(t[0]), int(t[1]); adj[u].add(v); adj[v].add(u)
# bipartition
side = [-1] * N
for s in range(N):
    if side[s] < 0:
        side[s] = 0; st = [s]
        while st:
            x = st.pop()
            for y in adj[x]:
                if side[y] < 0: side[y] = 1 - side[x]; st.append(y)
                assert side[y] != side[x]
def save(name):
    with open(os.path.join(D, name), 'w') as f:
        for u in range(N):
            for v in adj[u]:
                if u < v: f.write('%d %d\n' % (u, v))
cnt = sum(len(a) for a in adj) // 2
best = cnt
t0 = time.process_time(); it = 0; ties = 0
rnd = random.random
while True:
    it += 1
    if it & 63 == 0 and time.process_time() - t0 > TL: break
    v = random.randrange(N)
    old = adj[v]
    for u in old: adj[u].discard(v)
    adj[v] = set()
    sv = side[v]
    # optionally switch side
    ns = sv if rnd() < 0.85 else 1 - sv
    cand = [u for u in range(N) if side[u] != ns and u != v]
    cs = set(cand)
    conf = {}
    for u in cand:
        c = set()
        for w in adj[u]: c |= adj[w]
        c.discard(u)
        conf[u] = c & cs
    bestset = None
    for tr in range(6):
        rem = set(cand); chosen = []
        while rem:
            # pick min remaining-conflict vertex with noise
            bu = None; bk = 1e9
            for u in rem:
                k = len(conf[u] & rem) + rnd() * (1.5 if tr else 0.5)
                if k < bk: bk = k; bu = u
            chosen.append(bu); rem.discard(bu); rem -= conf[bu]
        if bestset is None or len(chosen) > len(bestset): bestset = chosen
    if len(bestset) >= len(old) or (len(bestset) == len(old) - 1 and cnt >= best - 2 and rnd() < 0.03):
        if len(bestset) == len(old): ties += 1
        cnt += len(bestset) - len(old)
        side[v] = ns
        adj[v] = set(bestset)
        for u in bestset: adj[u].add(v)
        if cnt > best:
            best = cnt; save('ls_best.txt')
            print('improved', best, 'it', it, 't', round(time.process_time() - t0, 1), flush=True)
    else:
        adj[v] = old
        for u in old: adj[u].add(v)
print('final best', best, 'iters', it, 'ties', ties, 'sizes', sum(side), flush=True)
save('ls_last.txt')
