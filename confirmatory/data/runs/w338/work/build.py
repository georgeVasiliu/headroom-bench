import numpy as np, itertools, pickle, lib
perms,pidx,inv=pickle.load(open('perms5.pkl','rb'))
S5=np.load('S5.npy'); I5=np.load('I5.npy')
def sq(i): return [list(perms[p]) for p in S5[i]]
def build(m,k,taus,sigma=None):
    # sigma: m x m latin square over 0..m-1 (default xor for m=4)
    if sigma is None: sigma=[[i^j for j in range(m)] for i in range(m)]
    L=[[0]*(m*k) for _ in range(m*k)]
    for i in range(m):
        for a in range(k):
            for j in range(m):
                for b in range(k):
                    L[i*k+a][j*k+b]=sigma[i][j]*k+taus[i][j][a][b]
    return L
