import sys, random, time, os
sys.setrecursionlimit(10000)
from beam import N, NB, NBM, BIT, coords, idx, valid, SOL, WD

def load(fn):
    return [idx(*map(int, l.split())) for l in open(fn) if l.strip()]

def write(P, fn):
    with open(fn, 'w') as f:
        for v in P: f.write('%d %d %d\n' % coords(v))

def main():
    tl = float(sys.argv[1]); seed = int(sys.argv[2])
    Lmin = int(sys.argv[3]); Lmax = int(sys.argv[4]); cap = int(sys.argv[5])
    src = sys.argv[6] if len(sys.argv) > 6 else SOL
    rng = random.Random(seed)
    P = load(src)
    bestlen = len(load(SOL))
    t0 = time.process_time()
    it = 0; imp = 0; plat = 0
    sample = rng.sample
    while time.process_time() - t0 < tl:
        it += 1
        n = len(P)
        if rng.random() < 0.5: P.reverse()
        L = rng.randint(Lmin, Lmax)
        if rng.random() < 0.12:
            i = n - 1 - L; j = n
            if i < 0: continue
        else:
            i = rng.randrange(0, n - L - 1); j = i + L + 1
        a = P[i]
        tgt = P[j] if j < n else -1
        mask = 0
        for v in P[:i + 1]: mask |= BIT[v]
        for v in P[:i]: mask |= NBM[v]
        for v in P[j:]: mask |= BIT[v]
        for v in P[j + 1:]: mask |= NBM[v]
        tm = NBM[tgt] if tgt >= 0 else 0
        old = j - i - 1
        best = [None, -1]
        nodes = [0]
        cur = []
        def dfs(h, m):
            nodes[0] += 1
            if nodes[0] > cap: return True
            nm = m | NBM[h]
            for w in sample(NB[h], 6):
                if not (m >> w) & 1:
                    if (tm >> w) & 1:
                        if len(cur) + 1 > best[1] or (len(cur) + 1 == best[1] and rng.random() < 0.3):
                            best[1] = len(cur) + 1; best[0] = cur + [w]
                            if best[1] > old: return True
                    else:
                        cur.append(w)
                        if tgt < 0 and len(cur) > best[1]:
                            best[1] = len(cur); best[0] = cur[:]
                            if best[1] > old:
                                cur.pop(); return True
                        if dfs(w, nm):
                            cur.pop(); return True
                        cur.pop()
            return False
        dfs(a, mask)
        if best[1] >= old and best[0] is not None:
            if best[1] > old: imp += 1
            else: plat += 1
            P = P[:i + 1] + best[0] + P[j:]
            if len(P) > bestlen:
                if valid(P):
                    bestlen = len(P); write(P, SOL)
                else:
                    print('BUG invalid'); return
    write(P, os.path.join(WD, 'cur_%d.txt' % seed))
    print('iters', it, 'imp', imp, 'plat', plat, 'len', len(P), 'best', bestlen)

main()
