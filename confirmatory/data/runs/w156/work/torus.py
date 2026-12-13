import sys,time
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(cells):
    mx=min(c[0] for c in cells); my=min(c[1] for c in cells)
    return tuple(sorted((c[0]-mx,c[1]-my) for c in cells))
shapes=set(); cur=list(P)
for _ in range(4):
    cur=[(y,-x) for (x,y) in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x,y) for (x,y) in cur]))
shapes=sorted(shapes)
def torus(w,h,tlim=5.0):
    # w = x period, h = y period
    pls=[]
    for s in shapes:
        for dx in range(w):
            for dy in range(h):
                mask=0; ok=True; seen=set()
                for (x,y) in s:
                    cx=(x+dx)%w; cy=(y+dy)%h; i=cy*w+cx
                    if i in seen: ok=False;break
                    seen.add(i); mask|=1<<i
                if ok: pls.append(mask)
    pls=list(set(pls))
    cellpl={}
    for m in pls:
        i=0; mm=m
        while mm:
            if mm&1: cellpl.setdefault(i,[]).append(m)
            mm>>=1; i+=1
    full=(1<<(w*h))-1
    t0=time.time(); stack=[]
    def dfs(cov):
        if cov==full: return True
        if time.time()-t0>tlim: raise TimeoutError
        free=(~cov)&full
        i=(free&-free).bit_length()-1
        for m in cellpl.get(i,()):
            if m&cov: continue
            stack.append(m)
            if dfs(cov|m): return True
            stack.pop()
        return False
    try:
        if dfs(0): return stack
        return None
    except TimeoutError:
        return 'TIME'
for w in range(2,25):
    for h in range(w,25):
        if (w*h)%7: continue
        if w*h>210: continue
        r=torus(w,h,3.0)
        print(w,h,r if isinstance(r,str) else ('YES %d'%len(r) if r else 'NO'),flush=True)
