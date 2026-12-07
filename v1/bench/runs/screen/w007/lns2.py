import sys, os, time, json, random
D = os.path.dirname(os.path.abspath(__file__))
N = 47
TL = float(sys.argv[1]); seed = int(sys.argv[2]); INIT = int(sys.argv[3]); NODELIM = int(sys.argv[4])
SMIN = int(sys.argv[5]) if len(sys.argv) > 5 else 8
SMAX = int(sys.argv[6]) if len(sys.argv) > 6 else 14
random.seed(seed)
T0 = time.process_time()
PIECE = ((0, 0), (0, 1), (0, 2), (0, 3), (1, 1), (2, 0), (2, 1))
shapes = set()
cur = list(PIECE)
for _ in range(4):
    cur = [(y, -x) for (x, y) in cur]
    for s in (cur, [(-x, y) for (x, y) in cur]):
        mx = min(c[0] for c in s); my = min(c[1] for c in s)
        shapes.add(tuple(sorted((c[0] - mx, c[1] - my) for c in s)))
shapes = sorted(shapes)

def unwrap(cells, w, h):
    x0, y0 = cells[0]
    out = []
    for x, y in cells:
        dx = (x - x0) % w
        if dx > w // 2: dx -= w
        dy = (y - y0) % h
        if dy > h // 2: dy -= h
        out.append((x0 + dx, y0 + dy))
    return out

pieces = []  # list of cell tuples
if INIT:
    f = json.load(open(os.path.join(D, "found_tor.json")))
    key = sorted(f.keys())[0] if len(sys.argv) <= 7 else sys.argv[7]
    _, w, h = key.split("_"); w = int(w); h = int(h)
    base = [unwrap([tuple(c) for c in p], w, h) for p in f[key]]
    best = None
    for tr in (0, 1):
        if tr:
            b2 = [[(y, x) for x, y in p] for p in base]; ww, hh = h, w
        else:
            b2 = base; ww, hh = w, h
        for ox in range(ww):
            for oy in range(hh):
                ps = []
                for p in b2:
                    for tx in range(-2, N // ww + 2):
                        for ty in range(-2, N // hh + 2):
                            ax = ox + tx * ww; ay = oy + ty * hh
                            q = [(x + ax, y + ay) for x, y in p]
                            if all(0 <= x < N and 0 <= y < N for x, y in q):
                                ps.append(tuple(q))
                if best is None or len(ps) > len(best):
                    best = ps
    pieces = best
    print("init", len(pieces))
else:
    for ln in open(os.path.join(D, "solution.txt")):
        t = ln.split()
        if t:
            v = list(map(int, t))
            pieces.append(tuple((v[2 * i], v[2 * i + 1]) for i in range(7)))

occ = [[-1] * N for _ in range(N)]
P = {}
nid = 0
for p in pieces:
    P[nid] = p
    for x, y in p: occ[y][x] = nid
    nid += 1

def save():
    bf = os.path.join(D, "best.txt")
    best = int(open(bf).read()) if os.path.exists(bf) else 1
    if len(P) > best:
        open(os.path.join(D, "solution.txt"), "w").write(
            "\n".join(" ".join("%d %d" % c for c in p) for p in P.values()) + "\n")
        open(bf, "w").write(str(len(P)))
save()

class Lim(Exception): pass

def window(x0, y0, ww, wh, allow_equal):
    global nid
    inside = set()
    for y in range(y0, y0 + wh):
        row = occ[y]
        for x in range(x0, x0 + ww):
            i = row[x]
            if i >= 0: inside.add(i)
    inside = [i for i in inside if all(x0 <= x < x0 + ww and y0 <= y < y0 + wh for x, y in P[i])]
    ins = set(inside)
    # local index: inner = smaller dim
    if ww <= wh:
        S = ww; O = wh
        idx = lambda lx, ly: ly * S + lx
        dec = lambda k: (k % S, k // S)
    else:
        S = wh; O = ww
        idx = lambda lx, ly: lx * S + ly
        dec = lambda k: (k // S, k % S)
    n = ww * wh
    m0 = 0
    nfree = 0
    for ly in range(wh):
        row = occ[y0 + ly]
        for lx in range(ww):
            i = row[x0 + lx]
            if i >= 0 and i not in ins:
                m0 |= 1 << idx(lx, ly)
            else:
                nfree += 1
    k = len(inside)
    H0 = nfree - 7 * k
    budget = H0 - (0 if allow_equal else 7)
    if budget < 0:
        return 0
    cover = [[] for _ in range(n)]
    for s in shapes:
        sw = max(c[0] for c in s); sh = max(c[1] for c in s)
        for ly in range(wh - sh):
            for lx in range(ww - sw):
                m = 0
                for dx, dy in s:
                    m |= 1 << idx(lx + dx, ly + dy)
                if m & m0: continue
                cover[(m & -m).bit_length() - 1].append(m)
    for c in cover: random.shuffle(c)
    full = (1 << n) - 1
    C0 = sum(1 << (o * S) for o in range(O))
    NC0 = full & ~C0
    NCL = full & ~(C0 << (S - 1))
    sol = []
    cnt = [0]
    def rec(m, holes):
        if m == full:
            return True
        cnt[0] += 1
        if cnt[0] > NODELIM: raise Lim
        E = full & ~m
        nb = ((E << 1) & NC0) | ((E >> 1) & NCL) | ((E << S) & full) | (E >> S)
        if holes + (E & ~nb).bit_count() > budget:
            return False
        p = (E & -E).bit_length() - 1
        for pm in cover[p]:
            if not (m & pm):
                sol.append(pm)
                if rec(m | pm, holes): return True
                sol.pop()
        if holes < budget:
            return rec(m | (1 << p), holes + 1)
        return False
    try:
        ok = rec(m0, 0)
    except Lim:
        return 0
    if not ok:
        return 0
    for i in inside:
        for x, y in P[i]: occ[y][x] = -1
        del P[i]
    for pm in sol:
        cells = []
        while pm:
            b = pm & -pm
            lx, ly = dec(b.bit_length() - 1)
            cells.append((x0 + lx, y0 + ly))
            pm ^= b
        P[nid] = tuple(cells)
        for x, y in cells: occ[y][x] = nid
        nid += 1
    return len(sol) - k

it = 0; succ = 0
while time.process_time() - T0 < TL:
    it += 1
    holes = [(x, y) for y in range(N) for x in range(N) if occ[y][x] < 0]
    if len(holes) < 11: break
    cx, cy = random.choice(holes)
    ww = random.randint(5, 8); wh = random.randint(SMIN, SMAX)
    if random.random() < 0.5: ww, wh = wh, ww
    x0 = min(max(cx - random.randint(0, ww - 1), 0), N - ww)
    y0 = min(max(cy - random.randint(0, wh - 1), 0), N - wh)
    eq = random.random() < 0.3
    g = window(x0, y0, ww, wh, eq)
    if g > 0:
        succ += 1
        save()
        print("t=%.1f it=%d pieces=%d" % (time.process_time() - T0, it, len(P)))
        sys.stdout.flush()
print("final", len(P), "iters", it)
open(os.path.join(D, "state.txt"), "w").write(
    "\n".join(" ".join("%d %d" % c for c in p) for p in P.values()) + "\n")
