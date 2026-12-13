import itertools, sys

def inter(sq):
    n=len(sq); tot=0
    for r in range(n):
        for s in range(r+1,n):
            pos=[0]*n
            for c in range(n): pos[sq[s][c]]=c
            seen=[False]*n
            for c in range(n):
                if not seen[c]:
                    c2=pos[sq[r][c]]
                    seen[c]=True; seen[c2]=True
                    if c2!=c and pos[sq[r][c2]]==c: tot+=1
    return tot

# dihedral D_10 cayley table
def mul(g,h):
    k,e=g; l,f=h
    return ((k + (l if e==0 else -l))%10, (e+f)%2)
els=[(k,e) for e in range(2) for k in range(10)]
sq=[[els.index(mul(g,h)) for h in els] for g in els]
print("D10 intercalates:", inter(sq))
open('d10.txt','w').write("\n".join(" ".join(map(str,row)) for row in sq)+"\n")
