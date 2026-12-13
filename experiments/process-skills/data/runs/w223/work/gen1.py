# L[(i,u)][(a,v)] = (i-a, u + eps(i,a)*v + h(i,a))
def build(eps=lambda i,a:1, h=lambda i,a:0):
    L=[[0]*20 for _ in range(20)]
    for i in range(4):
        for u in range(5):
            r=i*5+u
            for a in range(4):
                for v in range(5):
                    c=a*5+v
                    i1=(i^a)&3   # componentwise xor = subtraction in Z2^2
                    e=eps(i,a)
                    u1=(u + e*v + h(i,a))%5
                    L[r][c]=i1*5+u1
    return L
L=build()
open('s/c1.txt','w').write('\n'.join(' '.join(map(str,row)) for row in L)+'\n')
