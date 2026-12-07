import sys, time, random, math, os
import numpy as np
D = os.path.dirname(os.path.abspath(__file__))
mode = sys.argv[1]; seed = int(sys.argv[2]); T_LIM = float(sys.argv[3])
T0 = float(sys.argv[4]); T1 = float(sys.argv[5])
out = os.path.join(D, sys.argv[6]) if len(sys.argv) > 6 else os.path.join(D, 'best_%s_%d.txt' % (mode, seed))
random.seed(seed)
XR = len(sys.argv) > 7
R, K = 31, 16
t_start = time.time()

def load(p):
    return [[int(x) for x in ln.split()] for ln in open(p) if ln.strip()]

if mode == 'rand':
    M = [[random.randrange(3) for _ in range(K)] for _ in range(R)]
elif mode == 'lin':
    pts = [(x, y, z) for x in range(3) for y in range(3) for z in range(3)]
    forms = []
    for a in range(3):
        for b in range(3):
            for c in range(3):
                v = (a, b, c)
                nz = [t for t in v if t]
                if nz and nz[0] == 1:
                    forms.append(v)
    M = []
    for p in pts:
        row = [(f[0]*p[0] + f[1]*p[1] + f[2]*p[2]) % 3 for f in forms]
        row += [random.randrange(3) for _ in range(K - 13)]
        M.append(row)
    for _ in range(R - 27):
        M.append([random.randrange(3) for _ in range(K)])
else:
    M = load(os.path.join(D, mode))
M = np.array(M, dtype=np.int64)

# triple indexing
tid = {}
for i in range(K):
    for j in range(i+1, K):
        for l in range(j+1, K):
            tid[(i, j, l)] = len(tid)
NT = len(tid)
TI = []; W = []; A = []; B = []; WA = []; WB = []
for c in range(K):
    ti = []; w = []; a = []; b = []; wa = []; wb = []
    for j in range(K):
        if j == c: continue
        for l in range(j+1, K):
            if l == c: continue
            tr = tuple(sorted((c, j, l)))
            ws = {tr[0]: 9, tr[1]: 3, tr[2]: 1}
            ti.append(tid[tr]*27); w.append(ws[c]); a.append(j); b.append(l); wa.append(ws[j]); wb.append(ws[l])
    TI.append(np.array(ti)); W.append(np.array(w)); A.append(np.array(a)); B.append(np.array(b))
    WA.append(np.array(wa)); WB.append(np.array(wb))

cnt = np.zeros(NT*27, dtype=np.int64)
for (i, j, l), t in tid.items():
    codes = t*27 + 9*M[:, i] + 3*M[:, j] + M[:, l]
    np.add.at(cnt, codes, 1)
score = int((cnt > 0).sum())
best = score; bestM = M.copy()
print('init', score)

def save():
    with open(out, 'w') as f:
        for r in range(R):
            f.write(' '.join(str(int(x)) for x in bestM[r]) + '\n')

it = 0
T = T0
last_save = time.time()
rnd = random.random; rr = random.randrange
while True:
    if it % 500 == 0:
        el = time.time() - t_start
        if el > T_LIM: break
        fr = el / T_LIM
        T = T0 * (T1/T0)**fr
        if time.time() - last_save > 10:
            save(); last_save = time.time()
    it += 1
    r = (27 + rr(4)) if XR else rr(R); c = rr(K)
    old = int(M[r, c])
    new = (old + 1 + rr(2)) % 3
    row = M[r]
    base = TI[c] + WA[c]*row[A[c]] + WB[c]*row[B[c]]
    oi = base + W[c]*old
    ni = base + W[c]*new
    d = int(np.count_nonzero(cnt[ni] == 0)) - int(np.count_nonzero(cnt[oi] == 1))
    if d >= 0 or rnd() < math.exp(d / T):
        cnt[oi] -= 1; cnt[ni] += 1
        M[r, c] = new
        score += d
        if score > best:
            best = score; bestM = M.copy()
save()
print('iters', it, 'final', score, 'best', best)
# structure report
per = (cnt.reshape(NT, 27) > 0).sum(axis=1)
print('per-triple hist', np.bincount(per, minlength=28)[9:].tolist())
