def count(L,n):
    tot=0
    for r1 in range(n):
        a=L[r1]
        for r2 in range(r1+1,n):
            b=L[r2]
            p=[0]*n
            for cc in range(n): p[a[cc]]=b[cc]
            for x in range(n):
                if p[x]>x and p[p[x]]==x: tot+=1
    return tot
def grp(els,add,n):
    idx={e:i for i,e in enumerate(els)}
    return [[idx[add(els[r],els[c])] for c in range(n)] for r in range(n)]
n=4
els=[(a,b) for a in range(2) for b in range(2)]
print("Z2^2 n=4:",count(grp(els,lambda x,y:((x[0]+y[0])%2,(x[1]+y[1])%2),4),4))
n=16
els=[(a,b,c,d) for a in range(2) for b in range(2) for c in range(2) for d in range(2)]
print("Z2^4 n=16:",count(grp(els,lambda x,y:tuple((x[k]+y[k])%2 for k in range(4)),16),16))
n=20
els=[(a,b,c) for a in range(2) for b in range(2) for c in range(5)]
print("Z2^2xZ5:",count(grp(els,lambda x,y:((x[0]+y[0])%2,(x[1]+y[1])%2,(x[2]+y[2])%5),20),20))
# D20
els=[(i,s) for i in range(10) for s in range(2)]
print("D20:",count(grp(els,lambda x,y:((x[0]+(y[0] if x[1]==0 else -y[0]))%10,(x[1]+y[1])%2),20),20))
# F20 = Z5 : Z4 , action b a b^-1 = a^2
els=[(i,j) for i in range(5) for j in range(4)]
def fm(x,y):
    i,j=x; k,l=y
    return ((i + pow(2,j,5)*k)%5,(j+l)%4)
print("F20:",count(grp(els,fm,20),20))
# Z2 x D10  == Z2 x dihedral of order 10
els=[(e,i,s) for e in range(2) for i in range(5) for s in range(2)]
def fm2(x,y):
    e,i,s=x; f,j,t=y
    return ((e+f)%2,(i+(j if s==0 else -j))%5,(s+t)%2)
print("Z2xD10:",count(grp(els,fm2,20),20))
