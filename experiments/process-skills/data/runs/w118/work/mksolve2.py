import re
s=open('/work/solve.c').read()
s=s.replace('static int best=-1;','static int best=-1; static int pre=0; static uint64_t preboard[64];')
old='''  gen();tlimit=clock()+(clock_t)(tl*CLOCKS_PER_SEC);'''
new='''  gen();
  {FILE*pf=fopen(getenv("PREFILE"),"r"); int v[14];
   while(1){int n=0,t;
     while(n<14 && fscanf(pf,"%d",&t)==1){v[n++]=t;}
     if(n<14)break;
     int tr[7],tc[7]; for(int i=0;i<7;i++){tc[i]=v[2*i];tr[i]=v[2*i+1];}
     int found=-1;
     for(int i=0;i<npl&&found<0;i++){int match=1;
       for(int a=0;a<7;a++){int f=0;for(int b=0;b<7;b++)if(pls[i].r[b]==tr[a]&&pls[i].c[b]==tc[a]){f=1;break;}if(!f){match=0;break;}}
       if(match)found=i;}
     if(found<0){fprintf(stderr,"prefill piece not found\\n");exit(1);}
     for(int a=0;a<7;a++)board[pls[found].r[a]]|=(1ULL<<pls[found].c[a]);
     stack_pl[sp++]=found;
   }
   fclose(pf); pre=sp; best=sp; memcpy(best_pl,stack_pl,sizeof(int)*sp);
   fprintf(stderr,"prefilled %d\\n",pre);
  }
  memcpy(preboard,board,sizeof(board));
  tlimit=clock()+(clock_t)(tl*CLOCKS_PER_SEC);'''
assert old in s
s=s.replace(old,new)
old2='''    memset(board,0,sizeof(board));sp=0;empties=R*C;stop=0;nodes=0;nodelimit=perrun;'''
new2='''    memcpy(board,preboard,sizeof(board));sp=pre;empties=R*C-7*pre;stop=0;nodes=0;nodelimit=perrun;'''
assert old2 in s
s=s.replace(old2,new2)
open('/work/solve2.c','w').write(s)
print("ok")
