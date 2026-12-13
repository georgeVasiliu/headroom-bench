import numpy as np, time, sys
from core import *
rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 0)
TMAX=float(sys.argv[2]) if len(sys.argv)>2 else 50.0
t0=time.time()
bestx=None; bestE=10**18
def descend(st):
    while True:
        dl=st.deltas()
        j=int(np.argmin(dl))
        if dl[j]>=0: return
        st.flips(j+1)
# initial
for k in range(3):
    st=State(rng.choice([-1,1],N)); descend(st)
    if st.E<bestE: bestE=st.E; bestx=st.x.copy()
    print('init',k,st.E,round(time.time()-t0,2),flush=True)
st=State(bestx)
cur=st.E
while time.time()-t0<TMAX:
    # perturb
    k=rng.integers(2,12)
    js=rng.choice(N,k,replace=False)
    for j in js: st.flips(j+1)
    descend(st)
    if st.E<bestE:
        bestE=st.E; bestx=st.x.copy()
        np.save('best.npy',bestx)
        print('best',bestE,round(time.time()-t0,2),flush=True)
    elif st.E<=cur+ (0 if st.E<=cur else 200):
        cur=st.E
    else:
        # revert to best
        st=State(bestx); cur=st.E
print('final',bestE)
print(''.join('+' if v>0 else '-' for v in bestx))
