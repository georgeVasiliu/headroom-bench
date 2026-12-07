import sys, time, json, os
from lib import *
D = os.path.dirname(os.path.abspath(__file__))
tl = float(sys.argv[1])
res = {}
for h in map(int, sys.argv[2:]):
    t = time.time()
    cells = {(x, y) for x in range(N) for y in range(h)}
    ps, bd, st = solve_region(cells, tl)
    print("h", h, "pieces", None if ps is None else len(ps), "bound", bd, "max", N * h // 7, "status", st, "t", round(time.time() - t, 1), flush=True)
    if ps is not None:
        res[h] = ps
        json.dump(res, open(os.path.join(D, "strips_%s.json" % "_".join(sys.argv[2:])), "w"))
