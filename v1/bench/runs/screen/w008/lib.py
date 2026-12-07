import numpy as np, time
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix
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

def solve_region(cells, tl, gap=0.0):
    """cells: set of (x,y). returns (pieces, bound, status)"""
    cells = set(cells)
    idx = {c: i for i, c in enumerate(sorted(cells))}
    pl = []
    rows = []; cols = []
    for (x, y) in idx:
        for sh in shapes:
            p = [(x + dx, y + dy) for dx, dy in sh]
            if all(c in cells for c in p):
                k = len(pl); pl.append(p)
                for c in p:
                    rows.append(idx[c]); cols.append(k)
    if not pl:
        return [], 0, 0
    A = csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(idx), len(pl)))
    res = milp(c=-np.ones(len(pl)), constraints=LinearConstraint(A, -np.inf, 1),
               integrality=np.ones(len(pl)), bounds=Bounds(0, 1),
               options={"time_limit": tl, "mip_rel_gap": gap})
    if res.x is None:
        return None, None, res.status
    out = [pl[k] for k in range(len(pl)) if res.x[k] > 0.5]
    bd = getattr(res, "mip_dual_bound", None)
    return out, (-bd if bd is not None else None), res.status

def write(ps, path):
    with open(path, "w") as f:
        for p in ps:
            f.write(" ".join("%d %d" % c for c in p) + "\n")

def read(path):
    ps = []
    for ln in open(path):
        t = ln.split()
        if t:
            v = list(map(int, t))
            ps.append([(v[2 * i], v[2 * i + 1]) for i in range(7)])
    return ps
