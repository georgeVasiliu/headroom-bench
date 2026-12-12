def energy(a):
    N=len(a)
    return sum(sum(a[i]*a[i+k] for i in range(N-k))**2 for k in range(1,N))

def legendre(p):
    # quadratic residues
    chi=[0]*p
    for x in range(1,p):
        chi[(x*x)%p]=1
    return chi

best=[]
for p in [157,163,167,173,179,181,191,193,197,199,211,223,227,229,233,239,241,251]:
    chi=legendre(p)
    for conv in [0,1]:
        # map 0 -> +1 (conv 0) or -1 (conv 1)
        s=[1 if chi[i]==1 else (-1 if chi[i]==0 else (1 if conv==0 else -1)) for i in range(p)]
        # rotations
        for r in range(p):
            rot=s[r:]+s[:r]
            if p==178:
                best.append((energy(rot),p,r,conv,rot))
            else:
                # truncate to 178: drop last p-178 elements from either end
                for cut in range(0,min(p-178,20)+1):
                    t=rot[cut:cut+178]
                    best.append((energy(t),p,r,conv,cut,t))
best.sort(key=lambda x:x[0])
for b in best[:5]:
    print(b[:5])
print(len(best))
