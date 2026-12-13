import sys, random, subprocess, os

def readsq(fn):
    return [list(map(int,l.split())) for l in open(fn) if l.strip()]

def writesq(sq, fn):
    with open(fn,'w') as f:
        for row in sq: f.write(' '.join(map(str,row))+'\n')

def count(sq, fn='/tmp/_q.txt'):
    writesq(sq, fn)
    out = subprocess.run(['./ls','count',str(len(sq)),fn],capture_output=True,text=True).stdout
    return int(out.split()[1])

def prod(A,B):
    n1=len(A); n2=len(B)
    sq=[[0]*(n1*n2) for _ in range(n1*n2)]
    for x in range(n1):
        for a in range(n2):
            for y in range(n1):
                for b in range(n2):
                    sq[x*n2+a][y*n2+b] = A[x][y]*n2 + B[a][b]
    return sq

def cyclic(n):
    return [[(i+j)%n for j in range(n)] for i in range(n)]
