import sys, itertools
sys.path.insert(0,'/work/c')
from lib import I_of, z, dirprod

def table(elems, mul):
    idx={e:i for i,e in enumerate(elems)}
    n=len(elems)
    return [[idx[mul(a,b)] for b in elems] for a in elems]

# dihedral of order 20: (i,k) i in Z10, k in {0,1}
el=[(i,k) for k in (0,1) for i in range(10)]
def dmul(a,b):
    i,k=a; j,l=b
    if k==0: return ((i+j)%10,l)
    else: return ((i-j)%10,1-l)
D20=table(el,dmul)
print('D20',I_of(D20))
# frobenius Z5:Z4
el2=[(x,g) for g in range(4) for x in range(5)]
def fmul(a,b):
    x,g=a; y,h=b
    return ((x+pow(2,g,5)*y)%5,(g+h)%4)
print('Frob20',I_of(table(el2,fmul)))
# dicyclic
el3=[(i,k) for k in (0,1) for i in range(10)]
def qmul(a,b):
    i,k=a; j,l=b
    if k==0 and l==0: return ((i+j)%10,0)
    if k==0 and l==1: return ((i+j)%10,1)
    if k==1 and l==0: return ((i-j)%10,1)
    return ((i-j+5)%10,0)
print('Dic5',I_of(table(el3,qmul)))
# count involutions
for name,E,m in [('D20',el,dmul),('Frob',el2,fmul),('Dic5',el3,qmul)]:
    e=E[0]
    inv=0
    for x in E:
        # x*x == identity
        if m(x,x)==m(e,e): inv+=1
    print(name,'involutions',inv-1, 'pred', (inv-1)*100)
