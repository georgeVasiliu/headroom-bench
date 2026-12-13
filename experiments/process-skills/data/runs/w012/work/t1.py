from lib import *
# group tables of order 20 via generators: use Z2^2 x Z5, Z20, D20, Z5:Z4
import itertools
def cayley(elems, mul):
    n=len(elems); idx={e:i for i,e in enumerate(elems)}
    return [[idx[mul(a,b)] for b in elems] for a in elems]
# Z2^2 x Z5
E=[(a,i) for a in range(4) for i in range(5)]
mul=lambda x,y:((x[0]^y[0]),(x[1]+y[1])%5)
L=cayley(E,mul); print("Z2^2xZ5",count(L),check(L))
E=list(range(20)); mul=lambda x,y:(x+y)%20
L=cayley(E,mul); print("Z20",count(L),check(L))
# dihedral D20: r^i s^j
E=[(i,j) for i in range(10) for j in range(2)]
def mul(x,y):
    i,j=x; k,l=y
    if l==0: return ((i+k)%10,j)
    return ((i-k)%10,1-j)
L=cayley(E,mul); print("D20",count(L),check(L))
# Z5:Z4 frobenius
E=[(i,j) for i in range(5) for j in range(4)]
def mul(x,y):
    i,j=x;k,l=y
    # (i,j)*(k,l) = (i + 2^j k, j+l)
    return ((i+pow(2,j,5)*k)%5,(j+l)%4)
L=cayley(E,mul); print("Frob",count(L),check(L))
# 16+4 construction
def build():
    rows=[[0]*20]
    seen={(0,0)}
    for u in range(16):
        for w in range(4):
            if (u,w)==(0,0): continue
            p=[]
            for a in range(16): p.append(a^u)
            for b in range(4): p.append(16+(b^w))
            rows.append(p)
    return rows[:20]
L=build(); print("16+4",len(L),count(L),check(L))
save(L)
