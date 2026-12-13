s=open('lns.c').read()
A="""    int newtotal=nn+bestw;
    if(newtotal>ncur){
      { static unsigned char chk[NN]; memset(chk,0,sizeof(chk)); int bad=0;"""
B="""    int newtotal=nn+bestw; int bad=0;
    if(newtotal>ncur){
      { static unsigned char chk[NN]; memset(chk,0,sizeof(chk));"""
assert A in s
s=s.replace(A,B)
C="""        if(bad){ newtotal=-1; } }"""
D="""      }
      if(bad) newtotal=-1;
    }
    if(newtotal>ncur && !bad){"""
assert C in s
s=s.replace(C,D)
assert 'fopen("solution.txt","w")' in s
s=s.replace('fopen("solution.txt","w")','fopen("cand.txt","w")')
open('lns2.c','w').write(s)
print("ok")
