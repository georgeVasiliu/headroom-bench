import os
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np
n = 23
D = os.path.dirname(os.path.abspath(__file__))
w = np.exp(2j * np.pi * np.outer(np.arange(1, n), np.arange(1, 12)) / n)  # 22 x 11
best = -1; bc = None
CH = 1 << 16
bits = np.arange(21)
for start in range(0, 1 << 21, CH):
    x = np.arange(start, start + CH)
    c = np.ones((CH, 22))
    c[:, 1:] = 1 - 2.0 * ((x[:, None] >> bits[None, :]) & 1)
    lam = c @ w
    v = np.abs(c.sum(1)) * np.prod(np.abs(lam) ** 2, axis=1)
    k = int(np.argmax(v))
    if v[k] > best:
        best = v[k]; bc = c[k].copy()
print("best circulant det %.6g frac %.4f" % (best, best / 2.32e15))
print(bc.astype(int).tolist())
row = np.concatenate([[0], bc])
with open(os.path.join(D, "c_circ.txt"), "w") as f:
    for i in range(n):
        f.write(" ".join(str(int(v)) for v in np.roll(row, i)) + "\n")
