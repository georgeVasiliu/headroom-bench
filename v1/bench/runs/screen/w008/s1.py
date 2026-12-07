import sys, time, json, os
T0 = time.time()
D = os.path.dirname(os.path.abspath(__file__))
try:
    import scipy
    print("scipy", scipy.__version__)
    from scipy.optimize import milp
    print("milp ok")
except Exception as e:
    print("no scipy", e)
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

def tilings(a, b, s, maxsol, nodecap):
    n = a * b
    def red(x, y):
        k = y // b
        y -= k * b; x -= k * s
        return y * a + (x % a)
    by = [[] for _ in range(n)]
    for o, sh in enumerate(shapes):
        for y in range(b):
            for x in range(a):
                cs = set(red(x + dx, y + dy) for dx, dy in sh)
                if len(cs) != 7: continue
                m = 0
                for c in cs: m |= 1 << c
                for c in cs: by[c].append((m, o, x, y))
    full = (1 << n) - 1
    sols = []; nodes = [0]
    cur = []
    def rec(occ):
        if occ == full:
            sols.append(list(cur)); return
        nodes[0] += 1
        if nodes[0] > nodecap: return
        e = ~occ & full
        c = (e & -e).bit_length() - 1
        for m, o, x, y in by[c]:
            if m & occ: continue
            cur.append((o, x, y))
            rec(occ | m)
            cur.pop()
            if len(sols) >= maxsol or nodes[0] > nodecap: return
    rec(0)
    return sols

def count(til, a, b, s, ox, oy):
    tot = 0
    for o, x, y in til:
        w, h = dims[o]
        Y = y + oy; X = x + ox
        j0 = -(Y // b); j1 = (N - h - Y) // b
        for j in range(j0, j1 + 1):
            X0 = X + j * s
            i0 = -(X0 // a); i1 = (N - w - X0) // a
            if i1 >= i0: tot += i1 - i0 + 1
    return tot

def gen(til, a, b, s, ox, oy):
    out = []
    for o, x, y in til:
        w, h = dims[o]
        for j in range(-N, N + 1):
            for i in range(-3 * N, 3 * N + 1):
                bx = x + ox + i * a + j * s; by_ = y + oy + j * b
                if 0 <= bx and bx + w <= N and 0 <= by_ and by_ + h <= N:
                    out.append([(bx + dx, by_ + dy) for dx, dy in shapes[o]])
    return out

best = (0, None)
found = []
for area in (14, 21, 28, 35, 42, 49, 56):
    for a in range(1, area + 1):
        if area % a: continue
        b = area // a
        for s in range(a):
            if time.time() - T0 > 40: break
            sols = tilings(a, b, s, 6, 20000)
            if not sols: continue
            bl = 0; bi = None
            for til in sols:
                for oy in range(b):
                    for ox in range(a):
                        c = count(til, a, b, s, ox, oy)
                        if c > bl: bl = c; bi = (til, ox, oy)
            found.append((bl, a, b, s, bi))
            print("lattice", a, b, s, "nsol", len(sols), "best", bl, flush=True)
            if bl > best[0]:
                best = (bl, (a, b, s, bi))
                a_, b_, s_, (til, ox, oy) = best[1]
                ps = gen(til, a_, b_, s_, ox, oy)
                with open(os.path.join(D, "solution.txt"), "w") as f:
                    for p in ps:
                        f.write(" ".join("%d %d" % c for c in p) + "\n")
found.sort(key=lambda t: -t[0])
json.dump(found[:20], open(os.path.join(D, "found.json"), "w"))
print("best", best[0], "time", time.time() - T0)
