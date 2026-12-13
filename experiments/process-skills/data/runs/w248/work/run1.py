import numpy as np, time
from core import *
rng=np.random.default_rng(5)
best=None
t0=time.time()
for trial in range(4):
    x=rng.choice([-1,1],N)
    st=State(x)
    it=0
    while True:
        dl=st.deltas()
        j=int(np.argmin(dl))+1
        if dl[j-1]>=0: break
        st.flips(j); it+=1
    print('trial',trial,'E',st.E,'iters',it)
    if best is None or st.E<best[0]: best=(st.E,st.x.copy())
print('best',best[0],time.time()-t0)
np.save('greedy_best.npy',best[1])
print(''.join('+' if v>0 else '-' for v in best[1]))
