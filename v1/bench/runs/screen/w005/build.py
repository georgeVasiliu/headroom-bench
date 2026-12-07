import os
D = os.path.dirname(os.path.abspath(__file__))
E = [(i, e) for e in range(2) for i in range(5)]
idx = {g: k for k, g in enumerate(E)}
def mul(a, b):
    return ((a[0] + (b[0] if a[1] == 0 else -b[0])) % 5, a[1] ^ b[1])
def inv(a):
    return ((-a[0]) % 5, 0) if a[1] == 0 else a
n = 10
L = [[0] * 20 for _ in range(20)]
for r in range(n):
    for c in range(n):
        gr, gc = E[r], E[c]
        L[r][c] = idx[mul(gr, gc)]
        L[n + r][n + c] = idx[mul(gc, gr)]
        L[r][n + c] = n + idx[mul(inv(gr), gc)]
        L[n + r][c] = n + idx[mul(gc, inv(gr))]
open(os.path.join(D, 'd20.txt'), 'w').write('\n'.join(' '.join(map(str, r)) for r in L) + '\n')
print('ok')
