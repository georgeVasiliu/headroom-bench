import random, sys, time

D = (7, 8, 9)
N = 504

def idx(x, y, z):
    return (x * 8 + y) * 9 + z

nbl = [[] for _ in range(N)]
for x in range(7):
    for y in range(8):
        for z in range(9):
            i = idx(x, y, z)
            for d in (1, -1):
                nbl[i].append(idx((x + d) % 7, y, z))
                nbl[i].append(idx(x, (y + d) % 8, z))
                nbl[i].append(idx(x, y, (z + d) % 9))

def coords(i):
    z = i % 9
    i //= 9
    y = i % 8
    x = i // 8
    return (x, y, z)

cnt = [0] * N

class State:
    __slots__ = ('P', 'inp', 'cnt', 'journal')
    def __init__(self):
        self.P = []
        self.inp = 0
        self.cnt = [0] * N
        self.journal = []

    def push(self, v, front):
        if front:
            self.P.insert(0, v)
        else:
            self.P.append(v)
        self.inp |= (1 << v)
        c = self.cnt
        for u in nbl[v]:
            c[u] += 1
        self.journal.append((1, v, front))

    def pop(self, front):
        v = self.P.pop(0) if front else self.P.pop()
        self.inp &= ~(1 << v)
        c = self.cnt
        for u in nbl[v]:
            c[u] -= 1
        self.journal.append((0, v, front))

    def undo_to(self, mark):
        j = self.journal
        c = self.cnt
        while len(j) > mark:
            op, v, front = j.pop()
            if op == 1:
                # undo a push
                if front:
                    assert self.P[0] == v
                    self.P.pop(0)
                else:
                    assert self.P[-1] == v
                    self.P.pop()
                self.inp &= ~(1 << v)
                for u in nbl[v]:
                    c[u] -= 1
            else:
                # undo a pop
                if front:
                    self.P.insert(0, v)
                else:
                    self.P.append(v)
                self.inp |= (1 << v)
                for u in nbl[v]:
                    c[u] += 1

def free_opts(s, v):
    inp = s.inp
    c = s.cnt
    out = []
    for w in nbl[v]:
        if not (inp >> w) & 1 and c[w] == 1:
            out.append(w)
    return out

def extend(s, rng, warm=True, noise=0.0):
    """Greedily extend at both ends until stuck."""
    P = s.P
    c = s.cnt
    while True:
        inp = s.inp
        best = None
        bestkey = None
        # gather candidates at both ends
        for front in (True, False):
            e = P[0] if front else P[-1]
            for w in nbl[e]:
                if not (inp >> w) & 1 and c[w] == 1:
                    # warnsdorff: count free options of w after adding
                    o = 0
                    for u in nbl[w]:
                        if not (inp >> u) & 1 and u != w and c[u] == 0:
                            o += 1
                    key = o + (rng.random() * noise)
                    if bestkey is None or key < bestkey:
                        bestkey = key
                        best = (w, front)
        if best is None:
            return
        w, front = best
        s.push(w, front)

def greedy_full(rng, noise=1.0):
    s = State()
    # start from random vertex
    s.push(rng.randrange(N), False)
    extend(s, rng, noise=noise)
    return s

def to_text(P):
    return '\n'.join('%d %d %d' % coords(v) for v in P) + '\n'

def main():
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 0
    tlimit = float(sys.argv[2]) if len(sys.argv) > 2 else 30.0
    rng = random.Random(seed)
    t0 = time.time()
    best = []
    bestlen = 0
    it = 0
    while time.time() - t0 < tlimit:
        s = greedy_full(rng, noise=rng.choice([0.0, 0.5, 1.5, 3.0]))
        if len(s.P) > bestlen:
            bestlen = len(s.P)
            best = s.P[:]
            with open('/work/best_%d.txt' % seed, 'w') as f:
                f.write(to_text(best))
            print('seed', seed, 'iter', it, 'len', bestlen, 't=%.1f' % (time.time() - t0), flush=True)
        it += 1
    print('FINAL seed', seed, 'best', bestlen, 'iters', it)

main()
