import os, sys, time
sys.argv = [sys.argv[0], "none", "0", "1", "c_cd.txt"] + sys.argv[1:]
T = float(sys.argv[5])
D = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, D)
import importlib.util
src = open(os.path.join(D, "s.py")).read().split("best = -1e9")[0]
exec(src); T = float(sys.argv[5])
w = np.exp(2j * np.pi * np.outer(np.arange(1, n), np.arange(1, 12)) / n)
CH = 1 << 16
bits = np.arange(21)
cand = {}
for start in range(0, 1 << 21, CH):
    x = np.arange(start, start + CH)
    c = np.ones((CH, 22))
    c[:, 1:] = 1 - 2.0 * ((x[:, None] >> bits[None, :]) & 1)
    v = np.abs(c.sum(1)) * np.prod(np.abs(c @ w) ** 2, axis=1)
    for k in np.argsort(v)[-60:]:
        key = round(v[k] / 1e8)
        if key not in cand: cand[key] = c[k].copy()
keys = sorted(cand, reverse=True)
print("distinct top values", len(keys), [k / 1e7 for k in keys[:6]], flush=True)
best = np.log(2.1475e15); cnt = 0; moved = 0; bestl = -1
for key in keys:
    if time.process_time() - t0 > T: break
    row = np.concatenate([[0], cand[key]])
    M = np.array([np.roll(row, i) for i in range(n)])
    l0 = logdet(M)
    M = descend(M); l = logdet(M); cnt += 1
    if l > l0 + 1e-9: moved += 1
    bestl = max(bestl, l) if cnt > 1 else bestl
    if l > best + 1e-9:
        best = l; save(M); print("IMPROVED %.6g from circulant %.6g" % (np.exp(l), np.exp(l0)), flush=True)
print("descended", cnt, "moved", moved, "best non-top result %.6g" % np.exp(bestl))
