import sys
def double(src,dst):
    A=[[int(x) for x in l.split()] for l in open(src) if l.strip()]
    m=len(A)
    out=[]
    for i in range(m):
        for a in range(2):
            row=[]
            for j in range(m):
                for b in range(2):
                    row.append(2*A[i][j] + (a^b))
            out.append(row)
    with open(dst,'w') as f:
        for r in out: f.write(' '.join(map(str,r))+'\n')
double(sys.argv[1],sys.argv[2])
