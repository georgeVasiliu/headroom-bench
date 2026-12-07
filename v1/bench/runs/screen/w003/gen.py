import os
D = os.path.dirname(os.path.abspath(__file__))
# D5 elements (k,s) -> index k+5s
def mul(x, y):
    k, s = x % 5, x // 5
    l, t = y % 5, y // 5
    return ((k + (l if s == 0 else -l)) % 5) + 5 * (s ^ t)
def inv(x):
    k, s = x % 5, x // 5
    return x if s else (-k) % 5
n = 10
L = [[0] * 20 for _ in range(20)]
for r in range(n):
    for c in range(n):
        L[r][c] = mul(r, c)                    # A = r c
        L[r][n + c] = 10 + mul(inv(c), r)      # B = c^-1 r
        L[n + r][c] = 10 + mul(r, inv(c))      # C = r c^-1
        L[n + r][n + c] = mul(c, r)            # D = c r
with open(os.path.join(D, "solution.txt"), "w") as f:
    for row in L:
        f.write(" ".join(map(str, row)) + "\n")
print("written")
