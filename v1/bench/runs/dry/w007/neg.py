import os, sys, time
sys.argv = [sys.argv[0], "none", "0", "1", "c_neg.txt"] + sys.argv[1:]
D = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(D, "s.py")).read().split("best = -1e9")[0]
exec(src); T = float(sys.argv[5])
N = 22
zeta = np.exp(1j * np.pi / N)
ks = 2 * np.arange(11) + 1
w = zeta ** np.outer(np.arange(1, N), ks)          # 21 x 11
V = zeta ** np.outer(np.arange(N), ks)             # 22 x 11 eigenvectors
bvecs = {"ones": np.ones(N), "alt": (-1.0) ** np.arange(N), "half": np.where(np.arange(N) < 11, 1.0, -1.0),
         "q4": np.where((np.arange(N) // 2) % 2 == 0, 1.0, -1.0)}
names = list(bvecs)
combos = [(x, y) for x in names for y in names]
P = np.array([(bvecs[x] @ V) * np.conj(bvecs[y] @ V) for x, y in combos])   # ncombo x 11
CH = 1 << 15
bits = np.arange(21)
cand = {}
for start in range(0, 1 << 21, CH):
    x = np.arange(start, start + CH)
    c = 1 - 2.0 * ((x[:, None] >> bits[None, :]) & 1)
    lam = c @ w
    detC = np.prod(np.abs(lam) ** 2, axis=1)
    Q = 1.0 / np.where(np.abs(lam) < 1e-9, 1e-9, lam)
    val = detC[:, None] * np.abs(2 * (Q @ P.T).real) / N        # CH x ncombo
    flat = val.ravel()
    for k in np.argsort(flat)[-10:]:
        key = round(flat[k] / 1e8)
        if key not in cand:
            r, cb = divmod(int(k), len(combos))
            cand[key] = (c[r].copy(), cb)
keys = sorted(cand, reverse=True)
print("bordered negacyclic top", [k / 1e7 for k in keys[:8]], flush=True)

def build(c, cb):
    xn, yn = combos[cb]
    M = np.zeros((23, 23))
    M[0, 1:] = bvecs[xn]; M[1:, 0] = bvecs[yn]
    row = np.concatenate([[0], c])
    for i in range(N):
        for j in range(N):
            m = j - i
            M[1 + i, 1 + j] = row[m] if m >= 0 else -row[m + N]
    return M

best = -1e9; moved = 0; cnt = 0
for key in keys:
    if time.process_time() - t0 > T: break
    c, cb = cand[key]
    M = build(c, cb)
    l0 = logdet(M)
    if cnt == 0: print("top check det %.6g border %s" % (np.exp(l0), combos[cb]), flush=True)
    M = descend(M); l = logdet(M); cnt += 1
    if l > l0 + 1e-9: moved += 1
    if l > best + 1e-9:
        best = l; save(M); print("best %.6g from %.6g" % (np.exp(l), np.exp(l0)), flush=True)
print("descended", cnt, "moved", moved, "best %.6g frac %.4f" % (np.exp(best), np.exp(best) / 2.32e15))
