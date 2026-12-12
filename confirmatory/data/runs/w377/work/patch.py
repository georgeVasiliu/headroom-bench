import re
s=open('labs2.c').read()
s=s.replace('''    int *Ap=A+n;
    bestE=1LL<<60;
    clock_t t0=clock();''','''    int *Ap=A+n;
    bestE=1LL<<60;
    { FILE *f=fopen(BESTPATH,"r"); if(f){ char b[10000]; int len=fread(b,1,sizeof(b)-1,f); fclose(f); b[len]=0; int cnt=0; int tmp[400];
        for(int i=0;i<len;i++){ if(b[i]=='+')tmp[cnt++]=1; else if(b[i]=='-')tmp[cnt++]=-1; }
        if(cnt==n){ for(int i=0;i<n;i++)Ap[i]=tmp[i]; recompute(Ap); long long e=energy(); if(e<bestE){bestE=e; for(int i=0;i<n;i++)bestA[i]=tmp[i];} } } }
    clock_t t0=clock();''')
open('labs2.c','w').write(s)
print("patched")
