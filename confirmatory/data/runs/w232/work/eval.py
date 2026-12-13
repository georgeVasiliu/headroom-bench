#!/usr/bin/env python3
import sys
N=178
def energy(a):
    n=len(a); E=0
    for k in range(1,n):
        c=0
        for i in range(n-k): c+=a[i]*a[i+k]
        E+=c*c
    return E
def load(p):
    t=open(p).read()
    s=''.join(ch for ch in t if ch in '+-')
    return [1 if ch=='+' else -1 for ch in s]
def main():
    p=sys.argv[1]
    a=load(p)
    if len(a)==89:
        b=a[:]
        full=[0]*178
        for i in range(89):
            full[i]=b[i]
            full[178-1-i]= (1 if i%2==0 else -1)*b[i]
        a=full
    E=energy(a)
    print("E=%d SCORE=%d"%(E, 15842000000//E))
    print(''.join('+' if v>0 else '-' for v in a))
main()
