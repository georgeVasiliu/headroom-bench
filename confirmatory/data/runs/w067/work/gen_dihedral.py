n=20
# dihedral group order 20: elements (j,a), j in Z10, a in Z2; mult (i,a)(j,b)=(i+(-1)^a j, a+b)
def mul(x,y):
    i,a=x; j,b=y
    return ((i + (j if a==0 else -j))%10, (a+b)%2)
els=[(j,a) for a in range(2) for j in range(10)]
idx={e:k for k,e in enumerate(els)}
L=[[idx[mul(els[r],els[c])] for c in range(20)] for r in range(20)]
open('d20.txt','w').write("\n".join(" ".join(map(str,row)) for row in L)+"\n")
