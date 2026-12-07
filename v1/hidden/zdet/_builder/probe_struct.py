# Builder-only headroom probe: start from a structured matrix (skew Paley conference
# matrix of order 24 with row 0 and column 1 deleted, rows re-ordered so that the zeros
# sit on the diagonal, the one remaining nonzero diagonal entry set to 0), then
# (a) plain ascent, (b) simulated annealing on log|det| with single flips.
import sys, os, time
sys.path.insert(0, os.path.dirname(__file__))
from common import *
seed = int(sys.argv[1]); T = float(sys.argv[2])
rng = np.random.default_rng(seed); t0 = time.process_time()
q = 23
sq = {(x * x) % q for x in range(1, q)}
chi = lambda a: 0 if a % q == 0 else (1 if a % q in sq else -1)
C = np.zeros((24, 24))
C[0, 1:] = 1; C[1:, 0] = -1
for a in range(q):
    for b in range(q): C[1 + a, 1 + b] = chi(a - b)
assert np.allclose(C @ C.T, 23 * np.eye(24))
i, j = 0, 1
rows = [r for r in range(24) if r != i]; cols = [c for c in range(24) if c != j]
# column i=0 has no zero left; row j=1 has no zero left -> put row j at the slot of column i
order = []
for c in cols: order.append(j if c == i else c)
M = C[np.ix_(order, cols)].copy()
for s in (1, -1):
    M2 = M.copy(); M2[0, 0] = 0
    if s == -1: M2[0, 1:] *= -1   # sign variant of the bordering row
    print("structured start det ~ %.6g" % np.exp(logdet(M2)))
M[0, 0] = 0
assert all(M[k, k] == 0 for k in range(N)) and np.all(np.abs(M[~np.eye(N, dtype=bool)]) == 1)
ascend(M); print("after plain ascent det ~ %.6g" % np.exp(logdet(M)))
# simulated annealing with rank-one inverse updates
cur = logdet(M); best = cur; Mb = M.copy(); Mi = np.linalg.inv(M); it = 0
total = None
while True:
    el = time.process_time() - t0
    if el >= T: break
    temp = 0.08 * (1 - el / T) + 0.002
    for _ in range(2000):
        a, b = rng.integers(0, N, 2)
        if a == b: continue
        f = 1.0 - 2.0 * M[a, b] * Mi[b, a]
        af = abs(f)
        if af < 1e-6: continue
        d = np.log(af)
        if d >= 0 or rng.random() < np.exp(d / temp):
            delta = -2.0 * M[a, b]
            Mi -= delta * np.outer(Mi[:, a], Mi[b, :]) / f
            M[a, b] = -M[a, b]; cur += d
            if cur > best + 1e-9: best = cur; Mb = M.copy()
    Mi = np.linalg.inv(M); cur = logdet(M)
ascend(Mb)
print("probe struct+SA seed", seed, "T", T, "det ~ %.6g" % np.exp(logdet(Mb)))
write(Mb, os.path.join(os.path.dirname(__file__), 'probe_struct_seed%d.txt' % seed))
