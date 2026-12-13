import itertools
N=20
def score(L):
    cnt=0
    for r1 in range(N):
        a=L[r1]
        for r2 in range(r1+1,N):
            b=L[r2]
            for c1 in range(N):
                for c2 in range(c1+1,N):
                    if a[c1]==b[c2] and a[c2]==b[c1]: cnt+=1
    return cnt
# D10 x Z2 : D10 elements: 0..4 = r^i, 5..9 = s r^i
# multiply (g1,z1)*(g2,z2)
def mult_d10(x,y):
    if x<5:  # r^x
        if y<5: return (x+y)%5
        else: return 5+((x+y-5)%5)
    else:
        i=x-5
        if y<5: return 5+((i-y)%5)
        else: return (i-(y-5))%5
# encode D10xZ2 element as g*2+z, g in 0..9
def elt(g,z): return g*2+z
def mul(a,b):
    ga,za=divmod(a,2); gb,zb=divmod(b,2)
    return elt(mult_d10(ga,gb),(za+zb)%2)
def inv(a):
    for b in range(20):
        if mul(a,b)==0: return b
# table rows a, cols b -> a*b
L=[[mul(a,b) for b in range(N)] for a in range(N)]
print("D10xZ2",score(L))
# check latin
assert all(sorted(r)==list(range(20)) for r in L)
assert all(len(set(L[r][c] for r in range(20)))==20 for c in range(20))
open('d10z2.txt','w').write('\n'.join(' '.join(map(str,r)) for r in L)+'\n')
# D20: 0..9 = r^i, 10..19 = s r^i
def mult_d20(x,y):
    if x<10:
        if y<10: return (x+y)%10
        else: return 10+((x+y-10)%10)
    else:
        i=x-10
        if y<10: return 10+((i-y)%10)
        else: return (i-(y-10))%10
L2=[[mult_d20(a,b) for b in range(N)] for a in range(N)]
print("D20",score(L2))
open('d20.txt','w').write('\n'.join(' '.join(map(str,r)) for r in L2)+'\n')
# involutions count
print("inv count D10xZ2", sum(1 for a in range(1,20) if mul(a,a)==0))
print("inv count D20", sum(1 for a in range(1,20) if mult_d20(a,a)==0))
