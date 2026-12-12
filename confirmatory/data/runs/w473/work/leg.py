def energy(a):
    n=len(a); e=0
    for k in range(1,n):
        c=0
        for i in range(n-k): c+=a[i]*a[i+k]
        e+=c*c
    return e
p=179
# Legendre symbols mod 179
q={ (i*i)%p for i in range(1,p) }
leg=[1 if i in q else -1 for i in range(p)]  # index i = 0..178, leg[0]=-1
best=[]
for r in range(p):
    rot=[leg[(r+i)%p] for i in range(p)]
    # take 178 consecutive from the rotation (drop last)
    a=rot[:178]
    best.append((energy(a),r,'L'))
    a=rot[1:]
    best.append((energy(a),r,'L2'))
best.sort()
print(best[:5])
# Rudin-Shapiro
def rudin(n):
    a=[1]
    while len(a)<n:
        b=[x for x in a]; c=[(-1)**i*x for i,x in enumerate(a)]
        a=b+c
    return a[:n]
a=rudin(178); print('RS',energy(a))
# chirp / quadratic
for s in [1,3,5,7]:
    a=[1 if ((i*(i-1)//2)*s)%2==0 else -1 for i in range(178)]
    print('chirp',s,energy(a))
