def mult(x,y):
 i=x%10;a=x//10;j=y%10;b=y//10
 return ((i+(j if a==0 else -j))%10)+10*(a^b)
# old element -> (macro 0..3 = 2*a+parity, internal=i//2)
def rc(x):
 i=x%10;a=x//10
 return 2*a+(i%2),i//2
# new symbol -> old: macro w=2*a+p, internal k -> exponent=2*k+p, reflection a
def sym(w,k):return (2*k+(w%2))+10*(w//2)
R=[]
for u in range(4):
 for k in range(5):
  oldrow=(2*k+(u%2))+10*(u//2);row=[]
  for v in range(4):
   for l in range(5):
    oldcol=(2*l+(v%2))+10*(v//2);z=mult(oldrow,oldcol);w,h=rc(z)
    row.append(5*w+h)
  R.append(row)
with open('/work/d20_v4c5.txt','w') as f:
 for row in R:f.write(' '.join(map(str,row))+'\n')
