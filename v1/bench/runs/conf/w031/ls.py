import sys, time, random, os
# args: tlimit seed K p B infile(or -) tag
tlimit = float(sys.argv[1]); seed = int(sys.argv[2]); K = int(sys.argv[3])
p = float(sys.argv[4]); B = int(sys.argv[5]); infile = sys.argv[6]; tag = sys.argv[7]
random.seed(seed)
rnd = random.random; rc = random.choice; rr = random.randrange
HERE = os.path.dirname(os.path.abspath(__file__))
X, Y, Z = 7, 8, 9
N = X * Y * Z
co = [(x, y, z) for x in range(X) for y in range(Y) for z in range(Z)]
def vid(x, y, z): return ((x % X) * Y + (y % Y)) * Z + (z % Z)
adj = []
for (x, y, z) in co:
    adj.append((vid(x+1,y,z), vid(x-1,y,z), vid(x,y+1,z), vid(x,y-1,z), vid(x,y,z+1), vid(x,y,z-1)))
adjset = [frozenset(a) for a in adj]
def cd(a, b, n):
    d = abs(a - b)
    return d if d <= n - d else n - d
D = []
for (x, y, z) in co:
    D.append([cd(x, a, X) + cd(y, b, Y) + cd(z, c, Z) for (a, b, c) in co])
perms = []
for v in range(N):
    l = []
    for _ in range(16):
        a = list(adj[v]); random.shuffle(a); l.append(tuple(a))
    perms.append(l)

inP = [0] * N
cnt = [0] * N
def add(w):
    inP[w] = 1
    for x in adj[w]: cnt[x] += 1
def rem(w):
    inP[w] = 0
    for x in adj[w]: cnt[x] -= 1

def load(fn):
    P = []
    for ln in open(fn):
        t = ln.split()
        if t: P.append(vid(int(t[0]), int(t[1]), int(t[2])))
    return P
def save(P, fn):
    with open(fn + '.tmp', 'w') as f:
        for v in P: f.write('%d %d %d\n' % co[v])
    os.replace(fn + '.tmp', fn)

if infile != '-':
    P = load(os.path.join(HERE, infile))
else:
    P = [rr(N)]
for v in P: add(v)

best = None; nodes = 0; cur = []; tgt = 0; kk = 0; maxlen = 0; bset = None; Db = None

def rec(u, depth):
    global best, nodes
    for w in rc(perms[u]):
        if inP[w]: continue
        c = cnt[w]
        if c == 2:
            if w in bset:
                L = depth + 1
                if best is None or L > len(best) or (L == len(best) and rnd() < 0.5):
                    best = cur + [w]
                if L > kk: return True
        elif c == 1:
            if Db[w] - 1 <= maxlen - depth - 1:
                nodes -= 1
                if nodes < 0: return True
                add(w); cur.append(w)
                s = rec(w, depth + 1)
                cur.pop(); rem(w)
                if s: return True
    return False

def free(u, depth):
    global best, nodes
    for w in rc(perms[u]):
        if inP[w] or cnt[w] != 1: continue
        nodes -= 1
        if nodes < 0: return True
        add(w); cur.append(w)
        if len(cur) > len(best): best = cur[:]
        s = len(cur) >= maxlen or free(w, depth + 1)
        cur.pop(); rem(w)
        if s: return True
    return False

t0 = time.process_time()
bestP = P[:]; saved = len(P) if infile != '-' else 0
it = 0; nextrep = 5.0
outfn = os.path.join(HERE, 'best_%s.txt' % tag)
solfn = os.path.join(HERE, 'solution.txt')
try:
    sollen = len(load(solfn))
except Exception:
    sollen = 0
def flush():
    global saved, sollen
    if len(bestP) > saved:
        save(bestP, outfn); saved = len(bestP)
        if saved > sollen:
            save(bestP, solfn); sollen = saved
while True:
    it += 1
    if it & 255 == 0:
        el = time.process_time() - t0
        if el > nextrep:
            flush()
            print('t=%.0f it=%d cur=%d best=%d' % (el, it, len(P), len(bestP))); sys.stdout.flush()
            nextrep += 5.0
        if el > tlimit: break
    m = len(P)
    if m < 3 or rnd() < 0.12:
        # end move
        if rnd() < 0.5: P.reverse()
        k = rr(0, min(K, m - 1) + 1)
        i = m - 1 - k
        old = P[i+1:]
        for w in old: rem(w)
        best = []; cur = []; nodes = B * (k + 2); maxlen = k + 3
        free(P[i], 0)
        if len(best) >= k or (len(best) >= k - 2 and rnd() < p):
            new = best
        else:
            new = old
        for w in new: add(w)
        P[i+1:] = new
    else:
        k = rr(1, K + 1)
        i = rr(0, m - k - 1) if m - k - 1 > 0 else -1
        if i < 0: continue
        j = i + k + 1
        old = P[i+1:j]
        for w in old: rem(w)
        b = P[j]; bset = adjset[b]; Db = D[b]; sm = rnd() < p; kk = k - 3 if sm else k
        best = None; cur = []; nodes = B * k; maxlen = k + 2
        rec(P[i], 0)
        if best is not None and (len(best) >= k or sm):
            new = best
        else:
            new = old
        for w in new: add(w)
        P[i+1:j] = new
    if len(P) > len(bestP): bestP = P[:]
flush()
print('FINAL best=%d cur=%d it=%d' % (len(bestP), len(P), it))
