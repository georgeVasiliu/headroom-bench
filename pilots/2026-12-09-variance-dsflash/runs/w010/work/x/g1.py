import random
N=77
def load(fn):
    E=set()
    for ln in open(fn):
        t=ln.split()
        if len(t)==2:
            u,v=int(t[0]),int(t[1]); E.add((min(u,v),max(u,v)))
    return E
def cnmap(E):
    adj={}
    for (u,v) in E:
        adj.setdefault(u,set()).add(v); adj.setdefault(v,set()).add(u)
    cn={}
    for w,nb in adj.items():
        nb=sorted(nb)
        for i in range(len(nb)):
            for j in range(i+1,len(nb)):
                cn[(nb[i],nb[j])]=w
    return adj,cn
def cycles5(E):
    adj,cn=cnmap(E)
    out=[]
    for (a,b) in E:
        for w in adj.get(b,()):
            if w==a: continue
            for y in adj.get(a,()):
                if y==b or y==w: continue
                x=cn.get((min(w,y),max(w,y)))
                if x is not None and x!=a and x!=b:
                    out.append((a,b,w,x,y))
    return out
E=load('er8.txt')
print("edges",len(E))
c5=cycles5(E)
print("5cycles",len(c5))
# greedy deletion
def cnt_edges_in_cycles(c5):
    from collections import Counter
    c=Counter()
    for (a,b,w,x,y) in c5:
        for e in [(a,b),(b,w),(w,x),(x,y),(y,a)]:
            c[(min(e),max(e))]+=1
    return c
dele=0
cur=set(E)
while True:
    c5=cycles5(cur)
    if not c5: break
    c=cnt_edges_in_cycles(c5)
    e=c.most_common(1)[0][0]
    cur.discard(e); dele+=1
print("deletions",dele,"edges left",len(cur))
with open('sub1.txt','w') as f:
    for u,v in sorted(cur): f.write("%d %d\n"%(u,v))
