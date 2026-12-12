import numpy as np
N=178
def Eof(s):
    s=np.asarray(s,dtype=np.int64); c=np.correlate(s,s,'full')[len(s)-1:]
    return int((c[1:]**2).sum())
best=(10**9,None,None)
def consider(s,tag):
    global best
    e=Eof(s)
    if e<best[0]:
        best=(e,list(s),tag); print('new',e,N*N/(2*e),tag,flush=True)
def mseq(k,mask):
    st=1; out=[]
    for _ in range((1<<k)-1):
        out.append(st&1)
        fb=bin(st&mask).count('1')&1
        st=(st>>1)|(fb<<(k-1))
    return out
for k,mask in [(6,0b100001),(6,0b110001),(7,0b10000001),(7,0b10000011),(8,0b100011101),(8,0b100010101),(8,0b101110001)]:
    s=mseq(k,mask)
    # check period
    if len(set(tuple(s[i:]+s[:i]) for i in range(len(s))))!=len(s): 
        print('k',k,'mask',mask,'not full period',flush=True); continue
    base=[1 if b else -1 for b in s]; L=len(base)
    for sgn in (1,-1):
        for r in range(L):
            consider([sgn*base[(r+i)%L] for i in range(N)],('m',k,mask,sgn,r))
print('best',best[0],N*N/(2*best[0]),best[2])
open('/work/ms.txt','w').write(''.join('+' if v>0 else '-' for v in best[1])+'\n')
