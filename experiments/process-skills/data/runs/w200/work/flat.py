import numpy as np
N=178; M=512
def E_of(a):
    a=np.asarray(a,dtype=np.int64)
    s=0
    for k in range(1,N):
        c=int(np.dot(a[:N-k],a[k:])); s+=c*c
    return s
rng=np.random.default_rng(1)
best=(10**9,None)
tries=0
import time
t0=time.time()
while time.time()-t0<12:
    a=rng.integers(0,2,N)*2-1
    for it in range(60):
        A=np.fft.rfft(a.astype(float),M)
        mag=np.abs(A); mag[mag<1e-12]=1e-12
        A2=np.sqrt(M*N)/np.sqrt(M)*1.0*A/mag   # flat magnitude
        # keep DC phase etc
        b=np.fft.irfft(A2,M)[:N]
        a2=np.sign(b); a2[a2==0]=1
        if np.array_equal(a2,a): break
        a=a2
    e=E_of(a); tries+=1
    if e<best[0]:
        best=(e,a.copy()); print("E",e,"tries",tries,flush=True)
print("final best",best[0],"tries",tries,"time",time.time()-t0)
