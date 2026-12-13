def w(name,L):
    open(name,'w').write("\n".join(" ".join(str(x) for x in r) for r in L)+"\n")
# order 10: Z10
w('s10z.txt',[[(i+j)%10 for j in range(10)] for i in range(10)])
# order 10: D10 = Z5 x| Z2
D10=[[0]*10 for _ in range(10)]
for i in range(10):
    a,b=i%5,i//5
    for j in range(10):
        c,d=j%5,j//5
        D10[i][j]=((a+((-c) if b else c))%5)+5*((b+d)%2)
w('s10d.txt',D10)
# order 20: D20
D=[[0]*20 for _ in range(20)]
for i in range(20):
    a,b=i%10,i//10
    for j in range(20):
        c,d=j%10,j//10
        D[i][j]=(a+((-c) if b else c))%10+10*((b+d)%2)
w('s20d.txt',D)
# inflate2 of a given order10 square M
def inflate2(M,name):
    L=[[M[i%10][j%10]*2+((i//10+j//10)%2) for j in range(20)] for i in range(20)]
    w(name,L)
inflate2(D10,'s20i.txt')
