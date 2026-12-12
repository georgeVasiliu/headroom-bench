import sys
n=20
# dihedral group order 20: elements (r^k s^e). represent (k,e)
els=[(k,e) for e in range(2) for k in range(10)]
def mul(x,y):
    k1,e1=x; k2,e2=y
    if e1==0: return ((k1+k2)%10,e2)
    else:
        if e2==0: return ((k1-k2)%10,1)
        else: return ((k1-k2)%10,0)
idx={e:i for i,e in enumerate(els)}
L=[[idx[mul(els[r],els[c])] for c in range(n)] for r in range(n)]
open("d10.txt","w").write("\n".join(" ".join(map(str,row)) for row in L)+"\n")
