L=[[0,1,2,3,4,5],[1,0,3,2,5,4],[2,4,0,5,1,3],[3,5,1,4,0,2],[4,2,5,0,3,1],[5,3,4,1,2,0]]
n=6
tot=0
for i in range(n):
    for j in range(i+1,n):
        s=[0]*n
        for c in range(n): s[L[i][c]]=L[j][c]
        c2=sum(1 for x in range(n) if s[s[x]]==x and s[x]!=x)//2
        tot+=c2
        print(i,j,s,c2)
print("total",tot)
