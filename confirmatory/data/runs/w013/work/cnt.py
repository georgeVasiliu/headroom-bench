import sys
def count(L):
    n=len(L); c=0
    for r1 in range(n):
        a=L[r1]
        for r2 in range(r1+1,n):
            b=L[r2]
            for c1 in range(n):
                x=a[c1]; y=b[c1]
                for c2 in range(c1+1,n):
                    if a[c2]==y and b[c2]==x: c+=1
    return c
def read(fn):
    return [[int(x) for x in ln.split()] for ln in open(fn) if ln.split()]
if __name__=='__main__':
    print(count(read(sys.argv[1])))
