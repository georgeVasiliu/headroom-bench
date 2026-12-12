import glob, random, sys
from collections import defaultdict

def load_pool(files, minsize=20):
    paths = {}
    for fn in files:
        L = open(fn).read().split('\n')
        i = 0
        while i < len(L):
            if not L[i].strip(): break
            n = int(L[i])
            pts = tuple(tuple(map(int, L[i+1+k].split())) for k in range(n))
            i += 1 + n
            if n < minsize: continue
            key = frozenset(pts)
            if key in paths: continue
            paths[key] = pts
    return list(paths.values())

def main():
    files = sorted(glob.glob('/work/pool*.txt'))
    P = load_pool(files)
    print("paths:", len(P), file=sys.stderr)
    size = [len(p) for p in P]
    sets = [frozenset(p) for p in P]
    ep = [(p[0], p[-1]) for p in P]
    byend = defaultdict(list)
    for i, (a, b) in enumerate(ep):
        byend[a].append(i); byend[b].append(i)
    # compatibility: share exactly one position, that position an endpoint of both
    # DP backward over 9 layers
    NL = 9
    best = [None]*NL
    best[NL-1] = size[:]
    for z in range(NL-2, -1, -1):
        nxt = best[z+1]
        # group max over endpoint positions of next layer paths
        gm = defaultdict(lambda: (-1, -1, -1))  # top1 value, top2 value, top3
        gmp = defaultdict(lambda: [])
        for j in range(len(P)):
            for e in ep[j]:
                v = nxt[j]
                arr = gmp[e]
                if len(arr) < 3:
                    arr.append((v, j)); arr.sort(reverse=True)
                elif v > arr[-1][0]:
                    arr[-1] = (v, j); arr.sort(reverse=True)
        cur = [0]*len(P)
        for i in range(len(P)):
            a, b = ep[i]
            cand = gmp[a] + gmp[b]
            cand.sort(reverse=True)
            val = 0
            for v, j in cand:
                if j == i: continue
                # shared position(s) check
                inter = sets[i] & sets[j]
                if len(inter) != 1: continue
                s = next(iter(inter))
                if s not in ep[i] or s not in ep[j]: continue
                val = v; break
            cur[i] = size[i] + (val if val > 0 else 0)
        best[z] = cur
    print("DP best overall:", max(best[0]), file=sys.stderr)
    # randomized greedy chaining with disjointness of P0 and P8
    order0 = sorted(range(len(P)), key=lambda i: -best[0][i])[:400]
    bestchain = None; besttot = 0
    rnd = random.Random(12345)
    for trial in range(30000):
        i0 = rnd.choice(order0)
        chain = [i0]
        ok = True
        for z in range(1, NL):
            prev = chain[-1]
            a, b = ep[prev]
            entry = a if (len(chain) >= 2 and ep[prev][0] != chain_entry) else chain_entry if len(chain) >= 2 else None
            # determine which endpoint of prev is the entry (shared with previous layer)
            if len(chain) >= 2:
                pp = chain[-2]
                inter = sets[prev] & sets[pp]
                entry = next(iter(inter))
            else:
                entry = None
            cands = []
            for e in ep[prev]:
                if entry is not None and e == entry: continue
                for j in byend[e]:
                    if j == prev: continue
                    inter = sets[prev] & sets[j]
                    if len(inter) != 1: continue
                    s = next(iter(inter))
                    if s not in ep[prev] or s not in ep[j]: continue
                    if z == NL-1:
                        if sets[j] & sets[i0]: continue
                    cands.append((best[z][j], j))
            if not cands: ok = False; break
            cands.sort(reverse=True)
            top = cands[:4]
            pick = top[0] if rnd.random() < 0.5 else rnd.choice(top)
            chain.append(pick[1])
        if not ok: continue
        tot = sum(size[i] for i in chain)
        if tot > besttot:
            besttot = tot; bestchain = chain[:]
    print("best chain total:", besttot, [size[i] for i in bestchain], file=sys.stderr)
    # build 3D path
    out = []
    chain = bestchain
    entry = None
    for z, i in enumerate(chain):
        a, b = ep[i]
        if z == 0:
            # entry is the endpoint shared with next layer
            inter = sets[chain[0]] & sets[chain[1]]
            sh = next(iter(inter))
            start = b if a == sh else a
            seq = list(P[i]) if P[i][0] == start else list(reversed(P[i]))
        else:
            inter = sets[chain[z-1]] & sets[i]
            start = next(iter(inter))
            seq = list(P[i]) if P[i][0] == start else list(reversed(P[i]))
        assert seq[0] == start, (seq[0], start)
        for (x, y) in seq:
            out.append((x, y, z))
    # sanity: consecutive distinct
    with open('/work/struct.txt', 'w') as f:
        for (x, y, z) in out:
            f.write("%d %d %d\n" % (x, y, z))
    print("wrote", len(out), file=sys.stderr)

main()
