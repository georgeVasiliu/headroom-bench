N = 23
def ok_add(v, S):
    """True if adding point v to valid set S keeps it valid."""
    vx, vy = v
    for s in S:
        sx, sy = s
        dx = vx - sx; dy = vy - sy
        if dx % 3 == 0 and dy % 3 == 0:
            ex = dx // 3; ey = dy // 3
            if (sx + ex, sy + ey) in S: return False      # P=v,Q=s
            if (vx - ex, vy - ey) in S: return False      # P=s,Q=v
        # v as R with Q=s: P = 3v-2s
        if (3 * vx - 2 * sx, 3 * vy - 2 * sy) in S: return False
        # v as R with P=s: Q=(3v-s)/2
        ax = 3 * vx - sx; ay = 3 * vy - sy
        if ax % 2 == 0 and ay % 2 == 0 and (ax // 2, ay // 2) in S and (ax // 2, ay // 2) != v:
            return False
    return True
def write(S, path):
    with open(path, 'w') as f:
        for a, b in sorted(S): f.write("%d %d\n" % (a, b))
