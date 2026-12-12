import glob, random, sys
from collections import defaultdict

def load_pool(files, minsize=28):
    seen = set(); out = []
    for fn in files:
        L = open(fn).read().split('\n'); i = 0
        while i < len(L):
            if not L[i].strip(): break
            n = int(L[i]); pts = tuple(tuple(map(int, L[i+1+k].split())) for k in range(n)); i += 1+n
            if n < minsize: continue
            k = frozenset(pts)
            if k in seen: continue
            seen.add(k); out.append(pts)
    return out

def main():
    P = load_pool(sorted(glob.glob('/work/pool*.txt')))
    print("base paths:", len(P), file=sys.stderr)
    # candidates: all contiguous subpaths of size 22..34
    cand = {}
    for p in P:
        n = len(p)
        for lo in range(0, n):
            for hi in range(lo+22, min(n, lo+34)+1):
                sub = p[lo:hi]
                key = (frozenset(sub), sub[0], sub[-1])
                if key in cand: continue
                cand[key] = sub
    C = list(cand.values())
    print("candidates:", len(C), file=sys.stderr)
    sz = [len(c) for c in C]
    mask = []
    for c in C:
        m = 0
        for (x, y) in c: m |= 1 << (x*8+y)
        mask.append(m)
    ep = [(c[0], c[-1]) for c in C]
    byend = defaultdict(list)
    for i, (a, b) in enumerate(ep):
        byend[a].append(i); byend[b].append(i)
    for e in byend: byend[e].sort(key=lambda j: -sz[j])
    NL = 9
    bit = lambda p: 1 << (p[0]*8+p[1])
    # beam search
    beam = [(sz[i], (i,)) for i in range(len(C))]
    beam.sort(reverse=True)
    beam = beam[:600]
    for z in range(1, NL):
        new = []
        for tot, chain in beam:
            last = chain[-1]
            a, b = ep[last]
            if z == 1:
                free = None
            else:
                # entry is the endpoint shared with previous
                prev = chain[-2]
                inter = mask[prev] & mask[last]
                ent = None
                for e in (a, b):
                    if inter == bit(e): ent = e; break
                if ent is None: continue
                free = b if ent == a else a
            first = chain[0]
            for fe in ([free] if free is not None else [a, b]):
                cnt = 0
                for j in byend[fe]:
                    if j == last: continue
                    if mask[j] & mask[last] != bit(fe): continue
                    if z == NL-1 and (mask[j] & mask[first]) != 0: continue
                    new.append((tot+sz[j], chain+(j,)))
                    cnt += 1
                    if cnt >= 40: break
        if not new: break
        new.sort(reverse=True)
        # dedupe by last path keeping best
        seen = set(); bb = []
        for tot, ch in new:
            if ch in seen: continue
            seen.add(ch); bb.append((tot, ch))
            if len(bb) >= 800: break
        beam = bb
        print("level", z, "best", beam[0][0], "beam", len(beam), file=sys.stderr)
    besttot, chain = beam[0]
    print("best total:", besttot, [sz[i] for i in chain], file=sys.stderr)
    # build 3D path
    out = []
    for z, i in enumerate(chain):
        a, b = ep[i]
        if z == 0:
            nxt = chain[1]
            inter = mask[i] & mask[nxt]
            sh = a if inter == bit(a) else b
            start = b if sh == a else a
        else:
            prev = chain[z-1]
            inter = mask[prev] & mask[i]
            start = a if inter == bit(a) else b
        seq = list(C[i]) if ep[i][0] == start else list(reversed(C[i]))
        assert seq[0] == start
        for (x, y) in seq: out.append((x, y, z))
    with open('/work/struct.txt', 'w') as f:
        for (x, y, z) in out: f.write("%d %d %d\n" % (x, y, z))
    print("wrote", len(out), file=sys.stderr)

main()
