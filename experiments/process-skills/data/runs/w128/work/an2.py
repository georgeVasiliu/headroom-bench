import sys,collections,itertools
L=[list(map(int,l.split())) for l in open('best2.txt') if l.strip()]
n=20
E=[[0]*n for _ in range(n)]
for i in range(n):
    pos={L[i][c]:c for c in range(n)}
    for j in range(i+1,n):
        k=sum(1 for c in range(n) if L[i][c]<L[j][c] and L[j][pos[L[j][c]]]==L[i][c])
        E[i][j]=E[j][i]=k
# adjacency of perfect graph
A=[[1 if E[i][j]==10 else 0 for j in range(n)] for i in range(n)]
for i in range(n): A[i][i]=0
print("degrees",[sum(A[i]) for i in range(n)])
# clique number / find max cliques
cl=[]
def bk(R,P):
    if not P:
        cl.append(tuple(R)); return
    for v in list(P):
        bk(R+[v],[u for u in P if A[v][u]])
        P=[u for u in P if u!=v]
bk([],list(range(n)))
maxc=max(len(c) for c in cl)
print("max clique",maxc, [c for c in cl if len(c)==maxc][:10])
# common neighbor counts for adjacent pairs
cnt=collections.Counter()
for i in range(n):
    for j in range(i+1,n):
        cn=sum(A[i][k]&A[j][k] for k in range(n))
        cnt[(A[i][j],cn)]+=1
print(sorted(cnt.items()))
# print square
for r in L: print(' '.join('%2d'%v for v in r))
