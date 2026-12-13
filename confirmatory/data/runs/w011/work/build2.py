import sys
sys.path.insert(0,'/work')
from tools import count, save

# G = D_10 : elements (a,eps), a in Z5, eps in Z2
def mul(x,y):
    (a,e),(b,f) = x,y
    return ((a + (b if e==0 else -b)) % 5, (e+f)%2)
def inv(x):
    (a,e) = x
    if e==0: return ((-a)%5,0)
    return (a,1)   # reflections are involutions
G = [(a,e) for e in range(2) for a in range(5)]
gi = {g:i for i,g in enumerate(G)}

def build():
    # rows (i,alpha), cols (j,beta), symbol (x,gamma)
    L = []
    for i in G:
        for al in (0,1):
            row = []
            for j in G:
                for be in (0,1):
                    if al==0 and be==0:  x,gam = mul(inv(i),j), 0
                    elif al==0 and be==1: x,gam = mul(i,j), 1
                    elif al==1 and be==0: x,gam = mul(j,i), 1
                    else: x,gam = mul(j,inv(i)), 0
                    row.append(10*gam + gi[x])
            L.append(row)
    return L

L = build()
print('count', count(L))
save(L)
