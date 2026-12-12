import sys
s=''.join(open(sys.argv[1]).read().split())
a=[1 if c=='+' else -1 for c in s]
n=len(a); E=sum(sum(a[i]*a[i+k] for i in range(n-k))**2 for k in range(1,n))
print(n,E,15842/E, 15842000000//E)
