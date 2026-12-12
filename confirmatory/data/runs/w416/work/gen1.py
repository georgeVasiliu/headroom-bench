import sys
# 2x10 block construction: L[(a,i)][(b,j)] = (a+b mod2, B_{a,b}[i][j]), B_{a,0}=P, B_{a,1}=P^{-1}
def makeP(mode):
    def idx(a,b): return a*5+b
    def add(x,y): return idx((x//5+y//5)%2,(x%5+y%5)%5)
    def sub(x,y): return idx((x//5-y//5)%2,(x%5-y%5)%5)
    if mode=='Z2xZ5':
        return [[add(i,j) for j in range(10)] for i in range(10)], [[sub(j,i) for j in range(10)] for i in range(10)]
    else:
        return [[(i+j)%10 for j in range(10)] for i in range(10)], [[(j-i)%10 for j in range(10)] for i in range(10)]
mode = sys.argv[1] if len(sys.argv)>1 else 'Z2xZ5'
P,Q = makeP(mode)
L=[[0]*20 for _ in range(20)]
for a in range(2):
  for i in range(10):
    for b in range(2):
      B = P if b==0 else Q
      for j in range(10):
        L[a*10+i][b*10+j] = ((a+b)%2)*10 + B[i][j]
open('cand1.txt','w').write('\n'.join(' '.join(map(str,r)) for r in L)+'\n')
