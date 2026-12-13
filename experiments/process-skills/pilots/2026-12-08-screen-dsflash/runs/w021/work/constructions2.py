def energy(a):
    n=len(a); e=0
    for k in range(1,n):
        c=0
        for i in range(n-k): c+=a[i]*a[i+k]
        e+=c*c
    return e
best=(10**9,None)
# m-sequences via primitive polynomials (taps)
def mseq(deg, taps):
    L=(1<<deg)-1
    st=1
    out=[]
    for i in range(L):
        out.append(1 if (st&1) else -1)
        fb=0
        for t in taps:
            fb ^= (st>>(deg-t))&1
        st=(st>>1)|(fb<<(deg-1))
    return out
polys={8:[8,4,3,2],9:[9,4],10:[10,3],11:[11,2],12:[12,6,4,1]}
for deg,taps in polys.items():
    s=mseq(deg,taps); L=len(s)
    for sh in range(L):
        a=[s[(sh+i)%L] for i in range(178)]
        e=energy(a)
        if e<best[0]: best=(e,('mseq',deg,sh,a))
# Rudin-Shapiro
def rudin(n):
    # length 2^n
    a=[1]
    for _ in range(n):
        b=[]
        for i,x in enumerate(a):
            b.append(x)
        for i,x in enumerate(a):
            b.append(x*((-1)**i))
        a=b
    return a
for n in [8,9,10]:
    s=rudin(n); L=len(s)
    for sh in range(0,L):
        a=[s[(sh+i)%L] for i in range(178)]
        e=energy(a)
        if e<best[0]: best=(e,('rudin',n,sh,a))
# Thue-Morse and paperfolding segments
def thue(n):
    return [1 if bin(i).count('1')%2==0 else -1 for i in range(n)]
for n in [512,1024]:
    s=thue(n)
    for sh in range(n-178):
        a=s[sh:sh+178]
        e=energy(a)
        if e<best[0]: best=(e,('thue',n,sh,a))
print(best[0],best[1][:3])
print(''.join('+' if x>0 else '-' for x in best[1][3]))
