A=[[i^j for j in range(4)] for i in range(4)]
B=[[0,1,2,3,4],[1,0,3,4,2],[2,3,4,0,1],[3,4,1,2,0],[4,2,0,1,3]]
L=[]
for ra in range(4):
 for rb in range(5):
  row=[]
  for ca in range(4):
   for cb in range(5): row.append(5*A[ra][ca]+B[rb][cb])
  L.append(row)
with open('/work/solution.txt','w') as f:
 for row in L:f.write(' '.join(map(str,row))+'\n')
