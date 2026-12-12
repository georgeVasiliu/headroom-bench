import sys
N=int(sys.argv[1])
print('LB', sum((N//d+1)//2 for d in range(1,N+1)))
