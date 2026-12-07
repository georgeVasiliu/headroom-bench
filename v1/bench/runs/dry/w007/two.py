import os
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np
D_ = os.path.dirname(os.path.abspath(__file__))
m = 11
# all first rows
xa = np.arange(1 << 10); xb = np.arange(1 << 11)
a = np.zeros((1 << 10, m)); a[:, 1:] = 1 - 2.0 * ((xa[:, None] >> np.arange(10)[None, :]) & 1)
b = 1 - 2.0 * ((xb[:, None] >> np.arange(11)[None, :]) & 1)
w = np.exp(2j * np.pi * np.outer(np.arange(m), np.arange(0, 6)) / m)  # m x 6
ea = a @ w; eb = b @ w   # eigenvalues k=0..5
best = -1; bestcfg = None
def tr(e, sg, cj):
    return sg * (np.conj(e) if cj else e)
for sd in (1, -1):
    for cd in (0, 1):
        ed = tr(ea, sd, cd)
        for sc in (1, -1):
            for cc in (0, 1):
                ec = tr(eb, sc, cc)
                P = np.ones((1 << 10, 1 << 11))
                for k in range(1, 6):
                    P *= np.abs(np.outer(ea[:, k] * ed[:, k], np.ones(1 << 11)) - np.outer(np.ones(1 << 10), eb[:, k] * ec[:, k])) ** 2
                a0 = ea[:, 0].real[:, None]; d0 = ed[:, 0].real[:, None]
                b0 = eb[:, 0].real[None, :]; c0 = ec[:, 0].real[None, :]
                vb = -1
                for s2 in (1, -1):
                    for t2 in (1, -1):
                        V = P * np.abs(11 * (-d0 + b0 * t2 + s2 * c0 - s2 * t2 * a0))
                        k = int(np.argmax(V)); i, j = divmod(k, 1 << 11)
                        vb = max(vb, V[i, j])
                        if V[i, j] > best:
                            best = V[i, j]; bestcfg = (sd, cd, sc, cc, s2, t2, i, j)
                print("variant D=%+d%s C=%+d%s best %.6g" % (sd, "A^T" if cd else "A", sc, "B^T" if cc else "B", vb), flush=True)
print("best %.6g frac %.4f cfg %s" % (best, best / 2.32e15, bestcfg))
sd, cd, sc, cc, s2, t2, i, j = bestcfg
def circ(r):
    return np.array([[r[(q - p) % m] for q in range(m)] for p in range(m)])
A = circ(a[i]); B = circ(b[j])
Dm = sd * (A.T if cd else A); C = sc * (B.T if cc else B)
M = np.zeros((23, 23))
M[0, 1:12] = 1; M[0, 12:] = s2; M[1:12, 0] = 1; M[12:, 0] = t2
M[1:12, 1:12] = A; M[1:12, 12:] = B; M[12:, 1:12] = C; M[12:, 12:] = Dm
print("check det %.6g" % abs(np.linalg.det(M)))
with open(os.path.join(D_, "c_two.txt"), "w") as f:
    for r in M:
        f.write(" ".join(str(int(v)) for v in r) + "\n")
# bordered 22-circulant
n = 22
w2 = np.exp(2j * np.pi * np.outer(np.arange(1, n), np.arange(0, 12)) / n)
bb = -1; bc = None; bmode = None
bits = np.arange(21); CH = 1 << 16
for start in range(0, 1 << 21, CH):
    x = np.arange(start, start + CH)
    c = 1 - 2.0 * ((x[:, None] >> bits[None, :]) & 1)
    lam = np.abs(c @ w2)
    lam[:, 1:11] **= 2
    tot = np.prod(lam, axis=1)
    for md, col in (("ones", 0), ("alt", 11)):
        v = 22 * tot / np.maximum(lam[:, col], 1e-12)
        k = int(np.argmax(v))
        if v[k] > bb:
            bb = v[k]; bc = c[k].copy(); bmode = md
print("bordered 22-circulant best %.6g frac %.4f mode %s" % (bb, bb / 2.32e15, bmode))
row = np.concatenate([[0], bc])
M = np.zeros((23, 23))
bd = np.ones(22) if bmode == "ones" else np.array([(-1.0) ** q for q in range(22)])
M[0, 1:] = bd; M[1:, 0] = bd
for p in range(22):
    M[1 + p, 1:] = np.roll(row, p)
print("check det %.6g" % abs(np.linalg.det(M)))
with open(os.path.join(D_, "c_b22.txt"), "w") as f:
    for r in M:
        f.write(" ".join(str(int(v)) for v in r) + "\n")
