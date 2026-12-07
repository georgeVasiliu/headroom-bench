import sys, random, time, math, os
D = (7, 8, 9)
W = os.path.dirname(os.path.abspath(__file__))
A = sys.argv
seed = int(A[1]); TL = float(A[2])
init = A[3] if A[3] != '-' else None
T0 = float(A[4]); T1 = float(A[5]); LAM = float(A[6])
MEAN = float(A[7]); NOISE = float(A[8]); PMID = float(A[9]); KMAX = int(A[10])
T = T0
random.seed(seed)
N = 504
def idx(x, y, z): return (x * 8 + y) * 9 + z
def co(v): return (v // 72, (v // 9) % 8, v % 9)
nb = []
for v in range(N):
    c = co(v); l = []
    for k in range(3):
        for d in (1, -1):
            w = list(c); w[k] = (w[k] + d) % D[k]; l.append(idx(*w))
    nb.append(l)
def cd(a, b, n):
    d = abs(a - b); return min(d, n - d)
C = [co(v) for v in range(N)]
dist = [[cd(C[a][0], C[b][0], 7) + cd(C[a][1], C[b][1], 8) + cd(C[a][2], C[b][2], 9) for b in range(N)] for a in range(N)]
cnt = [0] * N; inp = [False] * N; path = []
F = [N]  # number of cells with cnt == 0
def push(w):
    inp[w] = True; path.append(w)
    f = 0
    for u in nb[w]:
        if cnt[u] == 0: f += 1
        cnt[u] += 1
    F[0] -= f
def pop():
    w = path.pop(); inp[w] = False
    f = 0
    for u in nb[w]:
        cnt[u] -= 1
        if cnt[u] == 0: f += 1
    F[0] += f
    return w
def add(w):
    inp[w] = True
    f = 0
    for u in nb[w]:
        if cnt[u] == 0: f += 1
        cnt[u] += 1
    F[0] -= f
def rem(w):
    inp[w] = False
    f = 0
    for u in nb[w]:
        cnt[u] -= 1
        if cnt[u] == 0: f += 1
    F[0] += f
def readsol(fn):
    return [idx(*map(int, l.split())) for l in open(fn) if l.strip()]
def save(p, fn):
    with open(fn, 'w') as f:
        for v in p: f.write('%d %d %d\n' % co(v))
if init:
    for v in readsol(os.path.join(W, init)): push(v)
else:
    push(random.randrange(N)); push(nb[path[0]][0])
solfile = os.path.join(W, 'solution.txt')
try: cur_best_file = len(readsol(solfile))
except Exception: cur_best_file = 0
rnd = random.random
def grow():
    e = path[-1]
    while True:
        best = None; bk = 1e9
        for w in nb[e]:
            if cnt[w] == 1 and not inp[w]:
                o = 0
                for u in nb[w]:
                    if cnt[u] == 0: o += 1
                k = (o if o > 0 else 9) + rnd() * NOISE
                if k < bk: bk = k; best = w
        if best is None: return
        path.append(best); add(best)
        e = best
budget = [0]
def dfs(cur, d, b, target, maxm, new):
    budget[0] -= 1
    if budget[0] < 0: return False
    db = dist[b]
    cands = nb[cur][:]
    random.shuffle(cands)
    for w in cands:
        if inp[w]: continue
        c = cnt[w]
        if c == 2 and db[w] == 1:
            if d + 1 >= target:
                new.append(w); add(w)
                return True
        elif c == 1 and db[w] > 1 and db[w] - 1 <= maxm - (d + 1):
            new.append(w); add(w)
            if dfs(w, d + 1, b, target, maxm, new): return True
            new.pop(); rem(w)
            if budget[0] < 0: return False
    return False
def middle():
    L = len(path)
    k = random.randint(1, KMAX)
    if k > L - 2: return
    i = random.randrange(0, L - k - 1); j = i + k + 1
    a = path[i]; b = path[j]
    old = path[i + 1:j]
    r = rnd()
    target = k + (0 if r < 0.4 else 1 if r < 0.6 else 2 if r < 0.7 else -1 if r < 0.85 else -2 if r < 0.95 else -3)
    if target < 1: return
    F0 = F[0]
    for w in old: rem(w)
    new = []
    budget[0] = 300
    if dfs(a, 0, b, target, k + 2, new):
        dE = (len(new) - k) + LAM * (F[0] - F0)
        if dE >= 0 or rnd() < math.exp(dE / T):
            path[i + 1:j] = new
            return
        for w in new: rem(w)
    for w in old: add(w)
grow()
best = list(path); bl = len(best)
t0 = time.process_time(); it = 0; lastp = t0
while True:
    it += 1
    if it & 255 == 0:
        now = time.process_time()
        if now - t0 > TL: break
        T = T0 * (T1 / T0) ** ((now - t0) / TL)
        if now - lastp > 10:
            lastp = now; print(it, len(path), bl, 'F', F[0], flush=True)
    if rnd() < PMID:
        middle()
        nl = len(path)
    else:
        if rnd() < 0.5: path.reverse()
        L = len(path); F0 = F[0]
        k = int(random.expovariate(1.0 / MEAN)) + 1
        if k > L - 2: k = L - 2
        saved = []
        for _ in range(k): saved.append(pop())
        grow()
        nl = len(path)
        dE = (nl - L) + LAM * (F[0] - F0)
        if not (dE >= 0 or rnd() < math.exp(dE / T)):
            while len(path) > L - k: pop()
            while saved: push(saved.pop())
            nl = L
    if nl > bl:
        bl = nl; best = list(path)
        if bl > cur_best_file:
            cur_best_file = bl; save(best, solfile)
save(best, os.path.join(W, 'best_%d.txt' % seed))
save(path, os.path.join(W, 'cur_%d.txt' % seed))
print('FINAL', bl, 'cur', len(path), 'iters', it, 'F', F[0])
