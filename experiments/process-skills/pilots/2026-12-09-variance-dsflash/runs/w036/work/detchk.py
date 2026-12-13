import sys
def det(M):
    n=len(M); M=[r[:] for r in M]; sign=1; prev=1
    for k in range(n-1):
        if M[k][k]==0:
            piv=-1
            for i in range(k+1,n):
                if M[i][k]!=0: piv=i;break
            if piv<0: return 0
            M[k],M[piv]=M[piv],M[k]; sign=-sign
        mk=M[k]
        for i in range(k+1,n):
            mi=M[i]
            for j in range(k+1,n):
                mi[j]=(mi[j]*mk[k]-mi[k]*mk[j])//prev
        prev=mk[k]
    return sign*M[n-1][n-1]
M=[]
for ln in open(sys.argv[1]):
    t=ln.split()
    if t: M.append([int(x) for x in t])
print(abs(det(M)))
