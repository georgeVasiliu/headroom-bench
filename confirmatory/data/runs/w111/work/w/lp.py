import numpy as np, itertools
from scipy.optimize import linprog
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def norm(c):
    mx=min(a for a,b in c); my=min(b for a,b in c)
    return tuple(sorted((a-mx,b-my) for a,b in c))
def orients():
    s=set(); cur=list(P)
    for _ in range(4):
        cur=[(y,-x) for (x,y) in cur]
        s.add(norm(cur)); s.add(norm([(-x,y) for (x,y) in cur]))
    return sorted(s)
OR=orients()
N=47
M=4  # modulus
# types: (tx,ty,orientation)
types=[]
for o in OR:
    for tx in range(M):
        for ty in range(M):
            vec=np.zeros((M,M))
            for (a,b) in o:
                vec[(tx+a)%M][(ty+b)%M]+=1
            types.append(vec)
# board
board=np.zeros((M,M))
for x in range(N):
    for y in range(N):
        board[x%M][y%M]+=1
# Fourier: characters w^x * v^y, w=e^{2pi i/M}, v=e^{2pi i/M}
W=np.exp(2j*np.pi/M)
def chars():
    for p in range(M):
        for q in range(M):
            yield p,q
def fhat(arr,p,q):
    s=0j
    for x in range(M):
        for y in range(M):
            s+=arr[x][y]*W**(p*x+q*y)
    return s
T=len(types)
A=[];B=[]
for p,q in chars():
    row=np.zeros(T,complex)
    for i,t in enumerate(types):
        row[i]=fhat(t,p,q)
    A.append(row.real); B.append(fhat(board,p,q).real)
    A.append(row.imag); B.append(fhat(board,p,q).imag)
A=np.array(A); B=np.array(B)
# variables: n (T) + h (M*M) ; sum n = k ; sum h = 4 ; A n + A h = B
# note fhat(h) uses same A matrix pattern for hole classes; holes only via class counts h
Ah=[]
for p,q in chars():
    row=np.zeros(M*M,complex)
    for i in range(M*M):
        e=np.zeros((M,M)); e[i//M][i%M]=1
        row[i]=fhat(e,p,q)
    Ah.append(row.real); Ah.append(row.imag)
Ah=np.array(Ah)
for k in [315,314,313,312,311,310,308,305,300,290]:
    Aub=np.vstack([A,Ah])
    bub=B
    Aeq=np.zeros((2,T+M*M))
    Aeq[0,:T]=1; Aeq[1,T:]=1
    beq=np.array([k,4.0])
    res=linprog(np.zeros(T+M*M),A_eq=Aeq,b_eq=beq,A_ub=Aub,b_ub=bub,bounds=[(0,None)]*(T+M*M),method='highs')
    print(k,res.status,res.message[:60] if res.status else "FEASIBLE")
