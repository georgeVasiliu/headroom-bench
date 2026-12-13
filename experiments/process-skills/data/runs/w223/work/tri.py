import itertools
L=[[int(x) for x in ln.split()] for ln in open('s/b6.txt') if ln.strip()]
n=6
print(L)
def pi(r1,r2):
    pos=[0]*n
    for c in range(n): pos[L[r2][c]]=c
    return [pos[L[r1][c]] for c in range(n)]
def k(r1,r2):
    p=pi(r1,r2); return sum(1 for c in range(n) if p[p[c]]==c and p[c]>c)
for r1 in range(n):
  for r2 in range(r1+1,n):
    print(r1,r2,k(r1,r2),pi(r1,r2))
