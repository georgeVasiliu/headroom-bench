import random, time, sys

N = 504
nbl = [[] for _ in range(N)]
for x in range(7):
    for y in range(8):
        for z in range(9):
            i = (x * 8 + y) * 9 + z
            a = [(x + 1) % 7, y, z]
            b = [(x - 1) % 7, y, z]
            c = [x, (y + 1) % 8, z]
            d = [x, (y - 1) % 8, z]
            e = [x, y, (z + 1) % 9]
            f = [x, y, (z - 1) % 9]
            for p in (a, b, c, d, e, f):
                nbl[i].append((p[0] * 8 + p[1]) * 9 + p[2])

def coords(i):
    z = i % 9
    i //= 9
    y = i % 8
    x = i // 8
    return (x, y, z)

def vidx(x, y, z):
    return (x * 8 + y) * 9 + z


class S:
    __slots__ = ('cnt', 'inp', 'nxt', 'prv', 'head', 'tail', 'two')
    def __init__(self):
        self.cnt = [0] * N
        self.inp = 0
        self.nxt = [-1] * N
        self.prv = [-1] * N
        self.head = -1
        self.tail = -1
        self.two = set()

    def _upd(self, u):
        if (self.inp >> u) & 1:
            return
        c = self.cnt[u]
        if c == 2:
            self.two.add(u)
        elif c > 2:
            self.two.discard(u)

    def push_front(self, v):
        self.prv[v] = -1
        self.nxt[v] = self.head
        if self.head >= 0:
            self.prv[self.head] = v
        else:
            self.tail = v
        self.head = v
        self.inp |= (1 << v)
        self.two.discard(v)
        c = self.cnt
        for u in nbl[v]:
            c[u] += 1
            self._upd(u)

    def push_back(self, v):
        self.nxt[v] = -1
        self.prv[v] = self.tail
        if self.tail >= 0:
            self.nxt[self.tail] = v
        else:
            self.head = v
        self.tail = v
        self.inp |= (1 << v)
        self.two.discard(v)
        c = self.cnt
        for u in nbl[v]:
            c[u] += 1
            self._upd(u)

    def pop_front(self):
        v = self.head
        self.head = self.nxt[v]
        if self.head >= 0:
            self.prv[self.head] = -1
        else:
            self.tail = -1
        self.inp &= ~(1 << v)
        self.nxt[v] = -1
        self.prv[v] = -1
        c = self.cnt
        for u in nbl[v]:
            c[u] -= 1
            self._upd(u)
        return v

    def pop_back(self):
        v = self.tail
        self.tail = self.prv[v]
        if self.tail >= 0:
            self.nxt[self.tail] = -1
        else:
            self.head = -1
        self.inp &= ~(1 << v)
        self.nxt[v] = -1
        self.prv[v] = -1
        c = self.cnt
        for u in nbl[v]:
            c[u] -= 1
            self._upd(u)
        return v

    def insert_between(self, u, v, w):
        # u,v consecutive in path, insert w between: u - w - v
        assert self.nxt[u] == v
        self.nxt[u] = w
        self.prv[w] = u
        self.nxt[w] = v
        self.prv[v] = w
        self.inp |= (1 << w)
        self.two.discard(w)
        c = self.cnt
        for t in nbl[w]:
            c[t] += 1
            self._upd(t)

    def length(self):
        n = 0
        v = self.head
        while v >= 0:
            n += 1
            v = self.nxt[v]
        return n

    def path(self):
        out = []
        v = self.head
        while v >= 0:
            out.append(v)
            v = self.nxt[v]
        return out

    def snap(self):
        return (self.inp, self.head, self.tail, self.cnt[:], self.nxt[:], self.prv[:], set(self.two))

    def rest(self, s):
        self.inp, self.head, self.tail = s[0], s[1], s[2]
        self.cnt = s[3][:]
        self.nxt = s[4][:]
        self.prv = s[5][:]
        self.two = set(s[6])


def extend(st, rng, noise=1.0, maxsteps=100000):
    """Greedy extend at ends, plus insert-into-edge moves."""
    for _ in range(maxsteps):
        inp = st.inp
        cnt = st.cnt
        best = None
        bestkey = None
        h = st.head
        t = st.tail
        for front in (0, 1):
            e = h if front else t
            for w in nbl[e]:
                if not (inp >> w) & 1 and cnt[w] == 1:
                    o = 0
                    for u in nbl[w]:
                        if u != e and not (inp >> u) & 1 and cnt[u] == 0:
                            o += 1
                    key = o + rng.random() * noise
                    if bestkey is None or key < bestkey:
                        bestkey = key
                        best = (w, front)
        if best is not None:
            if best[1]:
                st.push_front(best[0])
            else:
                st.push_back(best[0])
            continue
        # insertion move
        done = False
        cand = list(st.two)
        rng.shuffle(cand)
        for w in cand:
            if (inp >> w) & 1 or cnt[w] != 2:
                continue
            a = b = -1
            for u in nbl[w]:
                if (inp >> u) & 1:
                    a, b = b, u
            if a < 0 or b < 0:
                continue
            if st.nxt[a] == b:
                st.insert_between(a, b, w)
                done = True
                break
            if st.nxt[b] == a:
                st.insert_between(b, a, w)
                done = True
                break
        if not done:
            return


def save(path, fn):
    with open(fn, 'w') as f:
        for v in path:
            x, y, z = coords(v)
            f.write('%d %d %d\n' % (x, y, z))


def load(fn):
    st = S()
    vs = []
    for ln in open(fn):
        t = ln.split()
        if t:
            vs.append(vidx(int(t[0]), int(t[1]), int(t[2])))
    for v in vs:
        st.push_back(v)
    return st


def main():
    seed = int(sys.argv[1])
    tlimit = float(sys.argv[2])
    out = sys.argv[3] if len(sys.argv) > 3 else '/work/best.txt'
    initf = sys.argv[4] if len(sys.argv) > 4 else None
    rng = random.Random(seed)
    t0 = time.time()
    if initf:
        st = load(initf)
    else:
        st = S()
        st.push_back(rng.randrange(N))
        extend(st, rng, noise=1.0)
    best = st.path()
    bestlen = len(best)
    print('init', bestlen, flush=True)
    cur = st.snap()
    curlen = bestlen
    it = 0
    while time.time() - t0 < tlimit:
        it += 1
        # perturb
        k = 1 + int(rng.expovariate(0.25))
        if k > curlen - 1:
            k = curlen - 1
        end = rng.random() < 0.5
        for _ in range(k):
            if end:
                st.pop_front()
            else:
                st.pop_back()
        extend(st, rng, noise=rng.choice([0.0, 0.3, 1.0, 2.0]))
        nl = st.length()
        if nl > bestlen:
            bestlen = nl
            best = st.path()
            save(best, out)
            print('it', it, 'len', bestlen, 't=%.1f' % (time.time() - t0), flush=True)
        if nl >= curlen:
            cur = st.snap()
            curlen = nl
        else:
            if rng.random() < 0.02:
                cur = st.snap()
                curlen = nl
            else:
                st.rest(cur)
        if it % 2000 == 0 and curlen < bestlen - 5:
            # restart from best
            st = S()
            st.push_back(best[0])
            for v in best[1:]:
                st.push_back(v)
            curlen = st.length()
            cur = st.snap()
    print('FINAL', bestlen, 'iters', it)


main()
