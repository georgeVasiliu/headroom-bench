import sys, os, time, random
D = os.path.dirname(os.path.abspath(__file__))
T = float(sys.argv[1]); seed = int(sys.argv[2]); mode = sys.argv[3] if len(sys.argv) > 3 else 'load'
LIM = int(sys.argv[4]) if len(sys.argv) > 4 else 400
LMAX = int(sys.argv[5]) if len(sys.argv) > 5 else 16
random.seed(seed)
t0 = time.process_time()
NX, NY, NZ = 7, 8, 9
N = NX * NY * NZ
def vid(x, y, z): return (x % NX) * 72 + (y % NY) * 9 + (z % NZ)
def coords(v): return (v // 72, (v // 9) % 8, v % 9)
nb = []
for v in range(N):
    x, y, z = coords(v)
    nb.append((vid(x+1,y,z), vid(x-1,y,z), vid(x,y+1,z), vid(x,y-1,z), vid(x,y,z+1), vid(x,y,z-1)))
nbp = []
for v in range(N):
    l = []
    for _ in range(8):
        a = list(nb[v]); random.shuffle(a); l.append(tuple(a))
    nbp.append(l)

def valid(P):
    pos = {}
    for i, v in enumerate(P):
        if v in pos: return False
        pos[v] = i
    for i, v in enumerate(P):
        if i + 1 < len(P) and P[i+1] not in nb[v]: return False
        for w in nb[v]:
            j = pos.get(w)
            if j is not None and abs(j - i) != 1: return False
    return True

def save(P, name='solution.txt'):
    with open(os.path.join(D, name + '.tmp'), 'w') as f:
        for v in P: f.write('%d %d %d\n' % coords(v))
    os.replace(os.path.join(D, name + '.tmp'), os.path.join(D, name))

def load(name='solution.txt'):
    P = []
    for ln in open(os.path.join(D, name)):
        t = ln.split()
        if t: P.append(vid(int(t[0]), int(t[1]), int(t[2])))
    return P

def construct():
    P = []
    for k in range(8):
        u = (-3 * k) % 7
        if k == 0:
            P += [vid(u+1, 6, k), vid(u+2, 6, k)]
        else:
            P += [vid(u+3, 7, k), vid(u+2, 7, k), vid(u+2, 6, k)]
        for y in range(5, -1, -1):
            s = u + 2 * (6 - y)
            P += [vid(s, y, k), vid(s+1, y, k), vid(s+2, y, k)]
        P.append(vid(u, 7, k))
    return P

cur_best = load()
assert valid(cur_best)
if mode == 'construct':
    P = construct()
    print('construct len', len(P), 'valid', valid(P))
    if not valid(P):
        # longest valid prefix
        while not valid(P): P.pop()
        print('prefix', len(P))
    if len(P) > len(cur_best):
        save(P); cur_best = list(P)
    else:
        P = list(cur_best)
else:
    P = list(cur_best)
bestlen = len(cur_best)

inp = [0] * N
cnt = [0] * N
for v in P:
    inp[v] = 1
    for w in nb[v]: cnt[w] += 1

sys.setrecursionlimit(10000)
rr = random.randrange
nodes = 0
best = None
target = 0
bset = ()
stop = False
cur = []

def dfs(head):
    global nodes, best, stop
    nodes += 1
    if nodes > LIM:
        stop = True; return
    for w in nbp[head][rr(8)]:
        if inp[w]: continue
        c = cnt[w]
        if c == 1:
            inp[w] = 1
            for q in nb[w]: cnt[q] += 1
            cur.append(w)
            dfs(w)
            cur.pop()
            inp[w] = 0
            for q in nb[w]: cnt[q] -= 1
            if stop: return
        elif c == 2 and w in bset:
            if best is None or len(cur) + 1 > len(best) or (len(cur) + 1 == len(best) and rr(2)):
                best = cur + [w]
                if len(best) > target:
                    stop = True; return

def dfs_tail(head):
    global nodes, best, stop
    nodes += 1
    if nodes > LIM:
        stop = True; return
    if best is None or len(cur) > len(best):
        best = list(cur)
        if len(best) > target + 3:
            stop = True; return
    for w in nbp[head][rr(8)]:
        if inp[w]: continue
        if cnt[w] == 1:
            inp[w] = 1
            for q in nb[w]: cnt[q] += 1
            cur.append(w)
            dfs_tail(w)
            cur.pop()
            inp[w] = 0
            for q in nb[w]: cnt[q] -= 1
            if stop: return

DMAX = 9
def dfs_c(head):
    global nodes, best, stop
    nodes += 1
    if nodes > 300:
        stop = True; return
    for w in nbp[head][rr(8)]:
        if inp[w]: continue
        c = cnt[w]
        if c == 1:
            if len(cur) >= DMAX: continue
            inp[w] = 1
            for q in nb[w]: cnt[q] += 1
            cur.append(w)
            dfs_c(w)
            cur.pop()
            inp[w] = 0
            for q in nb[w]: cnt[q] -= 1
            if stop: return
        elif c == 2 and w in bset:
            if best is None or len(cur) + 1 > len(best):
                best = cur + [w]

def rem(v):
    inp[v] = 0
    for w in nb[v]: cnt[w] -= 1
def add(v):
    inp[v] = 1
    for w in nb[v]: cnt[w] += 1

def build4(nlay, order_seed):
    global P, nodes, best, stop, cur, bset, inp, cnt
    rnd = random.Random(order_seed)
    stripes = []
    for z in range(nlay):
        for h in range(2):
            y0 = ((-2 * z) % 4) + 4 * h
            s = []
            for x in range(7):
                s.append(vid(x, y0 - x + 1, z)); s.append(vid(x, y0 - x, z))
            stripes.append(s)
    allc = [v for s in stripes for v in s]
    inp = [0] * N; cnt = [0] * N
    for v in allc: add(v)
    assert all(cnt[v] <= 2 for v in allc)
    first = rnd.randrange(len(stripes))
    P = list(stripes[first])
    unused = [s for i, s in enumerate(stripes) if i != first]
    while unused:
        opt = None
        for end in range(2):
            P.reverse()
            removedP = []
            for t1 in range(7):
                if t1:
                    v = P.pop(); removedP.append(v); rem(v)
                a = P[-1]
                for ti, T0 in enumerate(unused):
                    for o in range(2):
                        T = T0 if o == 0 else T0[::-1]
                        for t2 in range(7):
                            if t2: rem(T[t2-1])
                            b = T[t2]; bset = nb[b]
                            if a in bset:
                                pass
                            nodes = 0; best = None; stop = False; cur = []
                            dfs_c(a)
                            if best is not None:
                                g = len(best) - t1 - t2 + rnd.random() * 0.5
                                if opt is None or g > opt[0]:
                                    opt = (g, end, t1, ti, o, t2, list(best))
                        for t2 in range(1, 7): add(T[t2-1])
            while removedP:
                v = removedP.pop(); P.append(v); add(v)
        P.reverse(); P.reverse()
        if opt is None: break
        g, end, t1, ti, o, t2, conn = opt
        # after the loop P has been reversed twice -> original orientation; end index e means reversed (e+1) times
        if end == 0: P.reverse()
        for _ in range(t1): rem(P.pop())
        T0 = unused.pop(ti)
        T = T0 if o == 0 else T0[::-1]
        for v in T[:t2]: rem(v)
        for v in conn: add(v)
        P += conn + T[t2:]
    for s in unused:
        for v in s: rem(v)
    return P

if mode == 'c4':
    bp = None; allb = []
    for os_ in range(int(sys.argv[6]) if len(sys.argv) > 6 else 3):
        Q = list(build4(8, seed * 100 + os_))
        print('build4', len(Q), valid(Q), 'cpu', time.process_time() - t0)
        if valid(Q) and (bp is None or len(Q) > len(bp)): bp = Q
        if valid(Q): allb.append(Q)
    P = list(bp)
    allb.sort(key=len, reverse=True)
    for i_, Q in enumerate(allb[:4]): save(Q, 'b%d.txt' % i_)
    inp = [0] * N; cnt = [0] * N
    for v in P: add(v)
elif mode == 'last':
    P = load(sys.argv[6])
    assert valid(P)
    inp = [0] * N; cnt = [0] * N
    for v in P: add(v)

it = 0; lastsave = t0; imp = 0
while True:
    it += 1
    if it % 64 == 0:
        now = time.process_time()
        if now - t0 > T: break
        if len(P) > bestlen and now - lastsave > 1.5:
            save(P); bestlen = len(P); lastsave = now
    n = len(P)
    if rr(100) < 12:
        if rr(2): P.reverse()
        L = rr(0, min(LMAX, n - 2))
        seg = P[n-L:] if L else []
        for v in seg:
            inp[v] = 0
            for w in nb[v]: cnt[w] -= 1
        a = P[n-L-1]
        nodes = 0; best = None; stop = False; target = L; cur = []
        dfs_tail(a)
        if best is not None and len(best) >= L:
            new = best
            if len(best) > L: imp += 1
        else:
            new = seg
        for v in new:
            inp[v] = 1
            for w in nb[v]: cnt[w] += 1
        P[n-L:] = new
    else:
        L = rr(1, LMAX + 1)
        if n - L - 2 < 1: continue
        i = rr(1, n - L)
        seg = P[i:i+L]
        for v in seg:
            inp[v] = 0
            for w in nb[v]: cnt[w] -= 1
        a = P[i-1]; b = P[i+L]
        bset = nb[b]
        nodes = 0; best = None; stop = False; target = L; cur = []
        dfs(a)
        if best is not None and len(best) >= L:
            new = best
            if len(best) > L: imp += 1
        else:
            new = seg
        for v in new:
            inp[v] = 1
            for w in nb[v]: cnt[w] += 1
        P[i:i+L] = new

if len(P) > bestlen and valid(P):
    save(P); bestlen = len(P)
print('iters', it, 'improvements', imp, 'final len', len(P), 'valid', valid(P), 'saved best', bestlen)
save(P, 'last_' + mode + str(seed) + '.txt')
