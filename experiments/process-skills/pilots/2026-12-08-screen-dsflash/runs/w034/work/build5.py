import sys
def build(L,primes,cap):
    A=[]
    for m in range(1,min(L,cap)+1):
        if any(m%q==0 for q in primes): continue
        stack=[m]
        while stack:
            v=stack.pop()
            A.append(v)
            for q in primes:
                if v*q<=cap: stack.append(v*q)
    return sorted(set(A))
A=build(12,(2,3,5),4000)[:100]
assert len(A)==100
open('solution.txt','w').write('\n'.join(map(str,A))+'\n')
print(A[-5:])
