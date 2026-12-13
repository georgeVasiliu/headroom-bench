import sys
# build group tables via multiplication tables of groups given as permutations of elements
def table_from_mult(elts, mult):
    n=len(elts); idx={e:i for i,e in enumerate(elts)}
    return [[idx[mult(a,b)] for b in elts] for a in elts]
# Dihedral D_10: elements (i,s) i in Z10, s in {0,1}; (i,s)*(j,t) = (i + (-1)^s j, s+t)
elts=[(i,s) for i in range(10) for s in range(2)]
def mult(a,b):
    i,s=a; j,t=b
    return ((i + (j if s==0 else -j))%10, (s+t)%2)
T=table_from_mult(elts,mult)
with open('dihedral.txt','w') as f:
    for row in T: f.write(' '.join(map(str,row))+'\n')
# Z2 x Z10
elts=[(i,s) for i in range(10) for s in range(2)]
def mult2(a,b): return ((a[0]+b[0])%10,(a[1]+b[1])%2)
T=table_from_mult(elts,mult2)
with open('z2z10.txt','w') as f:
    for row in T: f.write(' '.join(map(str,row))+'\n')
# Z20
elts=list(range(20)); T=table_from_mult(elts,lambda a,b:(a+b)%20)
with open('z20.txt','w') as f:
    for row in T: f.write(' '.join(map(str,row))+'\n')
# Z2^2 x Z5
elts=[(a,b) for a in range(4) for b in range(5)]
def mult3(x,y): return ((x[0]+y[0])%4,(x[1]+y[1])%5)
T=table_from_mult(elts,mult3)
with open('z4z5.txt','w') as f:
    for row in T: f.write(' '.join(map(str,row))+'\n')
# Frobenius Z5:Z4
elts=[(i,s) for i in range(5) for s in range(4)]
def mult4(a,b):
    i,s=a; j,t=b
    m=pow(2,s,5)  # 2 generates units mod5 order4
    return ((i + m*j)%5,(s+t)%4)
T=table_from_mult(elts,mult4)
with open('frob.txt','w') as f:
    for row in T: f.write(' '.join(map(str,row))+'\n')
