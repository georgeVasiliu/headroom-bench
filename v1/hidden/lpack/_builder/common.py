import numpy as np
from fractions import Fraction
N = 28; W = 2.0; H = 1.6
def exact_ok(C):
    """C: list of (x,y,r) decimal strings -> exact validity (same test as verify.py)"""
    F = [tuple(Fraction(s) for s in c) for c in C]
    for x, y, r in F:
        if r <= 0 or x - r < 0 or y - r < 0 or x + r > 2 or y + r > Fraction(8, 5): return False
        dx = 1 - x if x < 1 else 0; dy = 1 - y if y < 1 else 0
        if dx * dx + dy * dy < r * r: return False
    for i in range(len(F)):
        for j in range(i + 1, len(F)):
            if (F[i][0] - F[j][0]) ** 2 + (F[i][1] - F[j][1]) ** 2 < (F[i][2] + F[j][2]) ** 2: return False
    return True
def to_strings(X, shrink):
    return [("%.12f" % x, "%.12f" % y, "%.12f" % (r - shrink)) for x, y, r in X]
def safe_strings(X):
    """shrink radii until the rounded decimal solution is exactly valid"""
    for sh in (2e-11, 1e-10, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3):
        C = to_strings(X, sh)
        if exact_ok(C): return C
    return None
def write(C, path):
    with open(path, 'w') as f:
        for c in C: f.write(" ".join(c) + "\n")
def maxrad(x, y, placed):
    """largest radius of a circle at (x,y) inside L avoiding placed circles (<=0 if none)"""
    r = min(x, y, W - x, H - y)
    if x >= 1 and y >= 1: return -1.0
    dx = max(1 - x, 0.0); dy = max(1 - y, 0.0)
    if x > 1 or y > 1:
        # only one of dx,dy positive or the corner distance
        pass
    d = np.hypot(dx, dy)
    if x < 1 and y < 1: r = min(r, d)
    elif x >= 1: r = min(r, dy)       # y<1: distance to quadrant is dy
    else: r = min(r, dx)
    for (a, b, c) in placed:
        r = min(r, np.hypot(x - a, y - b) - c)
    return r
