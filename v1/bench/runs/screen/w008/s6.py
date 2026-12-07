import sys, time, os, random, json
D = os.path.dirname(os.path.abspath(__file__))
N = 47
PIECE = ((0, 0), (0, 1), (0, 2), (0, 3), (1, 1), (2, 0), (2, 1))
def norm(cells):
    mx = min(c[0] for c in cells); my = min(c[1] for c in cells)
    return tuple(sorted((c[0] - mx, c[1] - my) for c in cells))
shapes = set()
cur = list(PIECE)
for _ in range(4):
    cur = [(y, -x) for (x, y) in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x, y) for (x, y) in cur]))
shapes = sorted(shapes)
dims = [(max(c[0] for c in s) + 1, max(c[1] for c in s) + 1) for s in shapes]

def read(path):
    ps = []
    for ln in open(path):
        t = ln.split()
        if t:
            v = list(map(int, t))
            ps.append(tuple((v[2 * i], v[2 * i + 1]) for i in range(7)))
    return ps
def write(ps, path):
    with open(path + ".tmp", "w") as f:
        for p in ps:
            f.write(" ".join("%d %d" % c for c in p) + "\n")
    os.replace(path + ".tmp", path)

def gen(til, a, b, s, ox, oy, transpose):
    out = []
    for o, x, y in til:
        w, h = dims[o]
        for j in range(-(N // b) - 3, N // b + 4):
            X0 = x + ox + j * s; by_ = y + oy + j * b
            if not (0 <= by_ and by_ + h <= N): continue
            i0 = -(X0 // a)
            for i in range(i0, (N - w - X0) // a + 1):
                bx = X0 + i * a
                if 0 <= bx and bx + w <= N:
                    p = [(bx + dx, by_ + dy) for dx, dy in shapes[o]]
                    if transpose: p = [(yy, xx) for xx, yy in p]
                    out.append(tuple(p))
    return out

plc_cache = {}
def get_plc(W, H):
    key = (W, H)
    if key in plc_cache: return plc_cache[key]
    if W >= H: ix = lambda x, y: x * H + y
    else: ix = lambda x, y: y * W + x
    plc = [[] for _ in range(W * H)]
    for sh in shapes:
        w = max(c[0] for c in sh) + 1; h = max(c[1] for c in sh) + 1
        for x in range(W - w + 1):
            for y in range(H - h + 1):
                ids = [ix(x + dx, y + dy) for dx, dy in sh]
                m = 0
                for i in ids: m |= 1 << i
                plc[min(ids)].append(m)
    cells = [None] * (W * H)
    for x in range(W):
        for y in range(H):
            cells[ix(x, y)] = (x, y)
    plc_cache[key] = (plc, cells, ix)
    return plc_cache[key]

class Abort(Exception): pass

def search(free, need, plc, cap, randomize, rnd):
    waste = bin(free).count("1") - 7 * need
    if waste < 0: return None
    sol = []; failed = set(); nodes = [0]
    def rec(free, need, waste):
        if need == 0: return True
        nodes[0] += 1
        if nodes[0] > cap: raise Abort()
        key = (free, need)
        if key in failed: return False
        low = free & -free
        c = low.bit_length() - 1
        lst = plc[c]
        waste_done = False
        if randomize:
            lst = rnd.sample(lst, len(lst))
            if waste > 0 and rnd.random() < 0.1:
                if rec(free ^ low, need, waste - 1): return True
                waste_done = True
        for m in lst:
            if m & free == m:
                sol.append(m)
                if rec(free ^ m, need - 1, waste): return True
                sol.pop()
        if waste > 0 and not waste_done:
            if rec(free ^ low, need, waste - 1): return True
        failed.add(key)
        return False
    try:
        if rec(free, need, waste): return sol
    except Abort:
        return None
    return None

def ls(pieces, TL, seed, Lr=(9, 16), Sr=(5, 9), amax=130, CAP=4000, pp=0.7, tag=""):
    rnd = random.Random(seed)
    T0 = time.process_time()
    pieces = set(pieces)
    owner = {}
    for p in pieces:
        for c in p:
            assert c not in owner
            owner[c] = p
    def empties():
        return [(x, y) for x in range(N) for y in range(N) if (x, y) not in owner]
    emp = empties()
    while time.process_time() - T0 < TL:
        L = rnd.randint(*Lr); S = rnd.randint(*Sr)
        if L * S > amax: continue
        W, H = (L, S) if rnd.random() < 0.5 else (S, L)
        ex, ey = rnd.choice(emp)
        x0 = min(max(ex - rnd.randint(0, W - 1), 0), N - W)
        y0 = min(max(ey - rnd.randint(0, H - 1), 0), N - H)
        plc, cells, ix = get_plc(W, H)
        inside = set(); free = 0; nempty = 0
        for x in range(W):
            for y in range(H):
                c = (x0 + x, y0 + y)
                p = owner.get(c)
                if p is None:
                    free |= 1 << ix(x, y); nempty += 1
                else:
                    inside.add(p)
        if nempty < 7: continue
        rem = [p for p in inside if all(x0 <= cx < x0 + W and y0 <= cy < y0 + H for cx, cy in p)]
        for p in rem:
            for cx, cy in p: free |= 1 << ix(cx - x0, cy - y0)
        k = len(rem)
        sol = search(free, k + 1, plc, CAP, False, rnd)
        gain = 1
        if sol is None:
            if rnd.random() < pp:
                sol = search(free, k, plc, 1500, True, rnd); gain = 0
            if sol is None: continue
        for p in rem:
            pieces.discard(p)
            for c in p: del owner[c]
        for m in sol:
            cs = []
            while m:
                low = m & -m
                lx, ly = cells[low.bit_length() - 1]
                cs.append((x0 + lx, y0 + ly)); m ^= low
            p = tuple(cs)
            pieces.add(p)
            for c in p:
                assert c not in owner
                owner[c] = p
        emp = empties()
        if gain:
            save(pieces)
    return pieces

gbest = [len(read(os.path.join(D, "solution.txt")))]
def save(pieces):
    if len(pieces) > gbest[0]:
        gbest[0] = len(pieces)
        write(sorted(pieces), os.path.join(D, "solution.txt"))
        print("  NEW BEST", gbest[0], flush=True)

mode = sys.argv[1]
if mode == "multi":
    per = float(sys.argv[2]); nst = int(sys.argv[3]); seed0 = int(sys.argv[4])
    found = json.load(open(os.path.join(D, "found.json")))
    R = random.Random(seed0)
    for i in range(nst):
        bl, a, b, s, (til, ox, oy) = found[i % len(found)]
        if i >= len(found):
            ox = R.randrange(a); oy = R.randrange(b)
        tr = R.random() < 0.5
        st = gen(til, a, b, s, ox, oy, tr)
        res = ls(st, per, seed0 * 1000 + i)
        print("start", i, (a, b, s), ox, oy, tr, len(st), "->", len(res), flush=True)
        write(sorted(res), os.path.join(D, "res_%d_%d.txt" % (seed0, i)))
else:
    TL = float(sys.argv[2]); seed = int(sys.argv[3]); src = sys.argv[4]
    res = ls(read(os.path.join(D, src)), TL, seed)
    print("end", len(res))
    write(sorted(res), os.path.join(D, "cont_" + src))
