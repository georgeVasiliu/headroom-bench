# greedy: 28 times, place the largest circle that fits, centre chosen on a 0.02 grid.
# (cap the radius so the first few circles do not eat everything: cap = 0.25)
import sys, os
sys.path.insert(0, os.path.dirname(__file__))
from common import *
placed = []
g = [(i * 0.02, j * 0.02) for i in range(1, 100) for j in range(1, 80)]
for k in range(N):
    best = (-1, None)
    for (x, y) in g:
        r = min(maxrad(x, y, placed), 0.25)
        if r > best[0] + 1e-12: best = (r, (x, y))
    placed.append((best[1][0], best[1][1], best[0]))
C = safe_strings(placed)
print("greedy sum", sum(float(c[2]) for c in C)); write(C, os.path.join(os.path.dirname(__file__), 'greedy.txt'))
