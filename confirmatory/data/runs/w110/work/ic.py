import sys
def load(fn):
    return [list(map(int,l.split())) for l in open(fn) if l.split()]
def ic(L):
    n=len(L); pos=[[0]*n for _ in range(n)]
    for r in range(n):
        for c in range(n): pos[r][L[r][c]]=c
    tot=0
    for a in range(n):
        for b in range(a+1,n):
            for c in range(n):
                c2=pos[b][L[a][c]]
                if c2>c and pos[b][L[a][c2]]==c: tot+=1
    return tot
if __name__=="__main__":
    L=load(sys.argv[1]); print("ic",ic(L))
