import itertools
N=20
def count(L):
    c=0
    for r1 in range(N):
        a=L[r1]
        for r2 in range(r1+1,N):
            b=L[r2]
            for c1 in range(N):
                x=a[c1]; y=b[c1]
                for c2 in range(c1+1,N):
                    if a[c2]==y and b[c2]==x: c+=1
    return c
# cyclic
L=[[ (i+j)%N for j in range(N)] for i in range(N)]
print("Z20 cyclic:",count(L))
# Z2 x Z10 group table: elements (a,b) a in 0..1, b in 0..9
el=[(a,b) for a in range(2) for b in range(10)]
idx={e:i for i,e in enumerate(el)}
L=[[ idx[((el[i][0]+el[j][0])%2,(el[i][1]+el[j][1])%10)] for j in range(N)] for i in range(N)]
print("Z2xZ10:",count(L))
# D20 : r^k s^e
def dmul(x,y):
    a,b=x; c,d=y
    return ((a + (c if b==0 else -c))%10, (b+d)%2)
el=[(k,e) for k in range(10) for e in range(2)]
idx={e:i for i,e in enumerate(el)}
L=[[ idx[dmul(el[i],el[j])] for j in range(N)] for i in range(N)]
print("D20:",count(L))
open('d20.txt','w').write("\n".join(" ".join(map(str,r)) for r in L)+"\n")
