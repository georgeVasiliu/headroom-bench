import random, time, sys
DIMS = (7, 8, 9)
def build(dims):
    dx, dy, dz = dims
    n = dx*dy*dz
    def idx(x,y,z): return (x*dy + y)*dz + z
    masks = [0]*n
    for x in range(dx):
        for y in range(dy):
            for z in range(dz):
                i = idx(x,y,z); s = 0
                for j in (idx((x+1)%dx,y,z), idx((x-1)%dx,y,z),
                          idx(x,(y+1)%dy,z), idx(x,(y-1)%dy,z),
                          idx(x,y,(z+1)%dz), idx(x,y,(z-1)%dz)):
                    s |= 1 << j
                masks[i] = s
    return n, masks
n, M = build(DIMS)
pc = int.bit_count

def greedy(rng, start=None, mode=0):
    if start is None: start = rng.randrange(n)
    path = [start]; forb = 0; vis = 1 << start; cur = start
    while True:
        cand = M[cur] & ~forb & ~vis
        if not cand: break
        best = None; besti = -1
        c = cand
        while c:
            b = c & -c; i = b.bit_length()-1; c ^= b
            if mode == 0: sc = -pc(M[i] & ~forb & ~vis)
            elif mode == 1: sc = pc(M[i] & ~forb & ~vis)
            else: sc = -pc(M[i] & ~forb & ~vis) + rng.random()*0.5
            sc += rng.random()*1e-6
            if best is None or sc > best: best = sc; besti = i
        path.append(besti); forb |= M[cur]; vis |= 1 << besti; cur = besti
    return path

if __name__ == '__main__':
    t0 = time.time(); rng = random.Random(int(sys.argv[2]) if len(sys.argv)>2 else 1)
    best = []; it = 0; tl = float(sys.argv[1]) if len(sys.argv) > 1 else 5.0
    while time.time()-t0 < tl:
        p = greedy(rng, mode=rng.randrange(3)); it += 1
        if len(p) > len(best):
            best = p; print("iter", it, "len", len(p), "t", round(time.time()-t0,2), flush=True)
            with open('best_greedy.txt','w') as f:
                for v in best:
                    z = v % 9; y = (v//9) % 8; x = v//72
                    f.write("%d %d %d\n" % (x,y,z))
    print("final", len(best), "iters", it)
