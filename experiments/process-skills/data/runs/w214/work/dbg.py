import re
s=open('sa.c').read()
s=s.replace('''    if(total>best){''','''    { int bad=0; int rr,cc; for(rr=0;rr<N;rr++){int seen[N]={0}; for(cc=0;cc<N;cc++){ if(seen[L[rr][cc]])bad=1; seen[L[rr][cc]]=1;}}
      for(cc=0;cc<N;cc++){int seen[N]={0}; for(rr=0;rr<N;rr++){ if(seen[L[rr][cc]])bad=1; seen[L[rr][cc]]=1;}}
      if(bad){ printf("INVALID L at it=%ld type=%d\\n",it,type); return 1;} }
    if(total>best){''')
s=s.replace('if((it&1023)==0){','if(1){')
open('sa2.c','w').write(s)
