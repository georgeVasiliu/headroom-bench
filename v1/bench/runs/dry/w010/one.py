import sys, os
N = 23
D = os.path.dirname(os.path.abspath(__file__))
# forb[z] = list of (x,y) masks with x<z,y<z forming triple with z as max element
# triples: q, q+d, q+3d (d>0) and mirrored q, q+2d, q+3d
tr = []
for q in range(N):
    for d in range(1, N):
        if q + 3 * d < N:
            tr.append((q, q + d, q + 3 * d)); tr.append((q, q + 2 * d, q + 3 * d))
bymax = [[] for _ in range(N)]
for a, b, c in tr: bymax[c].append((1 << a) | (1 << b))
best = 0; sols = []
def dfs(z, mask, size):
    global best, sols
    if size + N - z < best: return
    if z == N:
        if size > best: best = size; sols = []
        sols.append(mask); return
    ok = True
    for m in bymax[z]:
        if mask & m == m: ok = False; break
    if ok: dfs(z + 1, mask | (1 << z), size + 1)
    dfs(z + 1, mask, size)
dfs(0, 0, 0)
print(best, len(sols))
for m in sols[:40]: print([i for i in range(N) if m >> i & 1])
A = [i for i in range(N) if sols[0] >> i & 1]
with open(os.path.join(D, 'prod.txt'), 'w') as f:
    for a in A:
        for b in A: f.write('%d %d\n' % (a, b))
