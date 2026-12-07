import sys, random, os, itertools
import numpy as np
D = os.path.dirname(os.path.abspath(__file__))
random.seed(int(sys.argv[1])); out = os.path.join(D, sys.argv[2])
pts = [(x, y, z) for x in range(3) for y in range(3) for z in range(3)]
basis = np.array([[x, y, z, x*x, y*y, z*z, x*y, x*z, y*z] for (x, y, z) in pts], dtype=np.int64) % 3  # 27 x 9
forms = []
for a in range(3):
    for b in range(3):
        for c in range(3):
            v = (a, b, c); nz = [t for t in v if t]
            if nz and nz[0] == 1: forms.append(v)
cols = [np.array([(f[0]*p[0]+f[1]*p[1]+f[2]*p[2]) % 3 for p in pts]) for f in forms]
allc = np.array(list(itertools.product(range(3), repeat=9)), dtype=np.int64)  # 19683 x 9
cand = (allc @ basis.T) % 3  # 19683 x 27
for step in range(3):
    k = len(cols)
    C = np.array(cols)
    pa = [(i, j) for i in range(k) for j in range(i+1, k)]
    P = np.array([9*C[i] + 3*C[j] for i, j in pa])  # P x 27
    sc = np.zeros(len(cand), dtype=np.int64)
    for s in range(0, len(cand), 400):
        ch = cand[s:s+400]
        codes = P[None, :, :] + ch[:, None, :]
        codes.sort(axis=2)
        sc[s:s+400] = (codes[:, :, 1:] != codes[:, :, :-1]).sum(axis=(1, 2)) + len(pa)
    order = np.argsort(-sc)
    lin_mask = (allc[:, 3:] == 0).all(axis=1)
    print('step', step, 'pairs', len(pa), 'best', sc[order[:5]].tolist(), 'coef', allc[order[0]].tolist(),
          'best linear', int(sc[lin_mask].max()), 'nbest', int((sc == sc[order[0]]).sum()))
    top = np.flatnonzero(sc == sc[order[0]])
    pick = int(random.choice(top.tolist()))
    v = cand[pick]
    codes = np.sort(P + v[None, :], axis=1)
    per = (codes[:, 1:] != codes[:, :-1]).sum(axis=1) + 1
    print('  picked', allc[pick].tolist(), 'hist', np.bincount(per, minlength=28)[9:].tolist())
    cols.append(v.copy())
C = np.array(cols)
with open(out, 'w') as f:
    for r in range(27):
        f.write(' '.join(str(int(C[i, r])) for i in range(16)) + '\n')
    for r in range(4):
        f.write(' '.join(str(random.randrange(3)) for i in range(16)) + '\n')
