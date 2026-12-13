import random, time, sys

def build(dims):
    dx, dy, dz = dims
    n = dx*dy*dz
    def idx(x,y,z): return (x*dy + y)*dz + z
    masks = [0]*n
    coords = [None]*n
    for x in range(dx):
        for y in range(dy):
            for z in range(dz):
                i = idx(x,y,z); coords[i]=(x,y,z); s = 0
                for j in (idx((x+1)%dx,y,z), idx((x-1)%dx,y,z),
                          idx(x,(y+1)%dy,z), idx(x,(y-1)%dy,z),
                          idx(x,y,(z+1)%dz), idx(x,y,(z-1)%dz)):
                    s |= 1 << j
                masks[i] = s
    return n, masks, coords

def to_text(path, coords):
    return "".join("%d %d %d\n" % coords[v] for v in path)
