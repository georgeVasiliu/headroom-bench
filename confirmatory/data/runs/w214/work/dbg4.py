s=open('sa.c').read()
s=s.replace('''      int rows[2]={r,s};
      long oldc=contrib_rows(rows,2);''','''      int rows[2]={r,s};
      if(it==1){ int q; printf("MOVE r=%d s=%d ns=%d S:",r,s,ns); for(q=0;q<ns;q++)printf(" %d",S[q]); printf("\\n");
        for(q=0;q<N;q++){ int a=q,b; for(b=q+1;b<N;b++){ if(a!=r&&a!=s&&b!=r&&b!=s) continue; int v=paircount(a,b); if(v!=cnt[a][b]) printf("STALE pair %d %d cnt=%d pc=%d\\n",a,b,cnt[a][b],v);} } }
      long oldc=contrib_rows(rows,2);
      if(it==1) printf("oldc=%ld\\n",oldc);''')
s=s.replace('''      long newc=contrib_rows(rows,2);
      long d=newc-oldc;''','''      long newc=contrib_rows(rows,2);
      if(it==1){ printf("newc=%ld d=%ld\\n",newc,newc-oldc); { int q; for(q=0;q<N;q++){ int a=q,b; for(b=q+1;b<N;b++){ if(a!=r&&a!=s&&b!=r&&b!=s) continue; int v=paircount(a,b); if(v!=cnt[a][b]) printf("STALE2 pair %d %d cnt=%d pc=%d\\n",a,b,cnt[a][b],v);} } } }
      long d=newc-oldc;''')
s=s.replace('if((it&1023)==0){','if(0){')
open('sa5.c','w').write(s)
