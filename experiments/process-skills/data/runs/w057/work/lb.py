N=650
# parity bound: pairs (d,m) with m odd contribute >=1
print("parity LB", sum(N//m for m in range(1,N+1,2)))
# random energy estimate: diagonal D
print("diag", sum((N//d)*(N//d+1)//2 for d in range(1,N+1)))
