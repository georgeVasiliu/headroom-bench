# Builder-only headroom probe (NOT the plain local search): iterated local search.
# From the current local optimum flip k random entries, re-ascend, accept if not worse.
import sys, os, time
sys.path.insert(0, os.path.dirname(__file__))
from common import *
seed = int(sys.argv[1]); T = float(sys.argv[2])
rng = np.random.default_rng(seed); t0 = time.process_time()
M = rng.choice([-1.0, 1.0], size=(N, N)); np.fill_diagonal(M, 0); ascend(M); cur = logdet(M)
while time.process_time() - t0 < T:
    M2 = M.copy()
    for _ in range(int(rng.integers(2, 7))):
        i, j = rng.integers(0, N, 2)
        if i != j: M2[i, j] = -M2[i, j]
    ascend(M2); l = logdet(M2)
    if l >= cur - 1e-12: M, cur = M2, l
print("probe ILS seed", seed, "T", T, "det ~ %.6g" % np.exp(cur))
write(M, os.path.join(os.path.dirname(__file__), 'probe_seed%d.txt' % seed))
