import os, sys, time
os.environ["OMP_NUM_THREADS"] = "1"; os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np
D_ = os.path.dirname(os.path.abspath(__file__))
T1 = float(sys.argv[1]); T2 = float(sys.argv[2]); seed = int(sys.argv[3])
rng = np.random.default_rng(seed)
t0 = time.process_time()
m = 11
xa = np.arange(1 << 10); xb = np.arange(1 << 11)
a = np.zeros((1 << 10, m)); a[:, 1:] = 1 - 2.0 * ((xa[:, None] >> np.arange(10)[None, :]) & 1)
b = 1 - 2.0 * ((xb[:, None] >> np.arange(11)[None, :]) & 1)
w = np.exp(2j * np.pi * np.outer(np.arange(m), np.arange(1, 6)) / m)
ea = a @ w; eb = b @ w          # k=1..5
a0 = a.sum(1); b0 = b.sum(1)
BORD = [(1, 1), (1, -1), (-1, 1), (-1, -1)]

def k0(A0, D0, B0, C0, s2, t2):
    return np.abs(11 * (-D0 + B0 * t2 + s2 * C0 - s2 * t2 * A0))

def bestover(P, A0, D0, B0, C0):
    bv = -1; bi = None
    for s2, t2 in BORD:
        V = P * k0(A0, D0, B0, C0, s2, t2)
        k = int(np.argmax(V))
        if V.flat[k] > bv:
            bv = V.flat[k]; bi = (k, s2, t2)
    return bv, bi

def block_descent(st):
    ia, idd, ib, ic, s2, t2 = st
    val = -1
    while True:
        old = val
        v = eb[ib] * eb[ic]
        P = np.prod(np.abs(ea * ea[idd][None, :] - v[None, :]) ** 2, axis=1)
        val, (ia, s2, t2) = bestover(P, a0, a0[idd], b0[ib], b0[ic])
        P = np.prod(np.abs(ea * ea[ia][None, :] - v[None, :]) ** 2, axis=1)
        val, (idd, s2, t2) = bestover(P, a0[ia], a0, b0[ib], b0[ic])
        u = ea[ia] * ea[idd]
        P = np.prod(np.abs(u[None, :] - eb * eb[ic][None, :]) ** 2, axis=1)
        val, (ib, s2, t2) = bestover(P, a0[ia], a0[idd], b0, b0[ic])
        P = np.prod(np.abs(u[None, :] - eb * eb[ib][None, :]) ** 2, axis=1)
        val, (ic, s2, t2) = bestover(P, a0[ia], a0[idd], b0[ib], b0)
        if val <= old * (1 + 1e-12):
            return val, (ia, idd, ib, ic, s2, t2)

def pair_descent(st, tlim):
    ia, idd, ib, ic, s2, t2 = st
    val = -1
    while time.process_time() - t0 < tlim:
        old = val
        v = eb[ib] * eb[ic]
        P = np.ones((1 << 10, 1 << 10))
        for k in range(5):
            P *= np.abs(np.outer(ea[:, k], ea[:, k]) - v[k]) ** 2
        val, (kk, s2, t2) = bestover(P, a0[:, None], a0[None, :], b0[ib], b0[ic])
        ia, idd = divmod(kk, 1 << 10)
        u = ea[ia] * ea[idd]
        P = np.ones((1 << 11, 1 << 11), dtype=np.float32)
        for k in range(5):
            P *= (np.abs(u[k] - np.outer(eb[:, k], eb[:, k])) ** 2).astype(np.float32) / 500
        val2, (kk, s2, t2) = bestover(P, a0[ia], a0[idd], b0[:, None], b0[None, :])
        ib, ic = divmod(kk, 1 << 11)
        val, st2 = block_descent((ia, idd, ib, ic, s2, t2))
        ia, idd, ib, ic, s2, t2 = st2
        if val <= old * (1 + 1e-12):
            break
    return val, (ia, idd, ib, ic, s2, t2)

def circ(r):
    return np.array([[r[(q - p) % m] for q in range(m)] for p in range(m)])

def build(st):
    ia, idd, ib, ic, s2, t2 = st
    M = np.zeros((23, 23))
    M[0, 1:12] = 1; M[0, 12:] = s2; M[1:12, 0] = 1; M[12:, 0] = t2
    M[1:12, 1:12] = circ(a[ia]); M[1:12, 12:] = circ(b[ib])
    M[12:, 1:12] = circ(b[ic]); M[12:, 12:] = circ(a[idd])
    return M

gbest = -1
def save(val, st):
    global gbest
    if val > gbest * (1 + 1e-12):
        gbest = val
        M = build(st)
        with open(os.path.join(D_, "c_z11.txt"), "w") as f:
            for r in M:
                f.write(" ".join(str(int(x)) for x in r) + "\n")
        print("saved %.6g (numpy det %.6g) st %s" % (val, abs(np.linalg.det(M)), st), flush=True)

top = {}
runs = 0
while time.process_time() - t0 < T1:
    st = (int(rng.integers(1024)), int(rng.integers(1024)), int(rng.integers(2048)), int(rng.integers(2048)), 1, 1)
    val, st = block_descent(st)
    runs += 1
    key = round(float(val) / 1e9)
    if key not in top: top[key] = st
    save(val, st)
keys = sorted(top, reverse=True)
print("phase1 runs", runs, "distinct", len(keys), "top", [k / 1e6 for k in keys[:8]], flush=True)
for key in keys:
    if time.process_time() - t0 > T1 + T2: break
    val, st = pair_descent(top[key], T1 + T2)
    print("pair from %.4g -> %.6g" % (key * 1e9, val), flush=True)
    save(val, st)
print("best %.6g frac %.4f" % (gbest, gbest / 2.32e15))
