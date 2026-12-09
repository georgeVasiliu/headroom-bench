import sys
A=[int(x) for x in open(sys.argv[1])]
n=len(A);s=set();p=set()
for i in range(n):
  ai=A[i]
  for j in range(i,n):
    s.add(ai+A[j]);p.add(ai*A[j])
print(sys.argv[1],"n=%d sum=%d prod=%d tot=%d score=%d max=%d"%(n,len(s),len(p),len(s)+len(p),10100-len(s)-len(p),max(A)))
