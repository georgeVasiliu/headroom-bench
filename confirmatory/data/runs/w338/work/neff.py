import numpy as np, pickle
perms,pidx,inv=pickle.load(open('perms5.pkl','rb'))
S=np.load('S5.npy'); Is=np.load('I5.npy')
n=5
comp=np.zeros((120,120),dtype=np.int64)
for i,p in enumerate(perms):
    for j,q in enumerate(perms):
        comp[i,j]=pidx[tuple(p[q[k]] for k in range(n))]
gv=np.array([sum(1 for k in range(n) if p[p[k]]==k) for p in perms])
def neff_rows(A):
    # A: 5 row-perm indices. returns array over all B
    tot=np.zeros(S.shape[0],dtype=np.int64)
    for a in range(5):
        ia=inv[A[a]]
        for ap in range(5):
            w=comp[S[:,ap],ia]
            tot+=gv[w]
    return tot
A0=np.load('S5.npy')[0]
print('A0 rows',A0, 'I',Is[0])
N0=neff_rows(A0)
print('max N_eff vs Z5:',N0.max(),'dist top:',np.sort(N0)[-10:])
# A with I=4: find one
idx4=np.where(Is==4)[0][0]
A1=S[idx4]; print('A1',A1)
N1=neff_rows(A1)
print('max N_eff vs tau4:',N1.max(), np.sort(N1)[-10:])
np.save('N0.npy',N0); np.save('N1.npy',N1)
