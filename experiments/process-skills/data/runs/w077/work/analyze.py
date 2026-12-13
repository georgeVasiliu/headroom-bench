N=650
s=open('cur_best.txt').read().strip()
f=[0]+[1 if c=='+' else -1 for c in s]
F=[0]*(N+1)
for m in range(1,N+1): F[m]=F[m-1]+f[m]
w=[0]+[N//m for m in range(1,N+1)]
print("E=",sum(w[m]*F[m]*F[m] for m in range(1,N+1)))
contrib=[(w[m]*F[m]*F[m],m,w[m],F[m]) for m in range(1,N+1)]
contrib.sort(reverse=True)
print("top contribs (contrib,m,w,F):")
for c in contrib[:25]: print(c)
print("sum top25",sum(c[0] for c in contrib[:25]),"total",sum(c[0] for c in contrib))
print("F[1..60]",F[1:61])
# check multiplicativity
import math
def is_mult(f):
    for a in range(1,N+1):
        for b in range(1,N+1):
            if a*b<=N and f[a*b]!=f[a]*f[b]: return False
    return True
print("mult?",is_mult(f))
