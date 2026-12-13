static int find_place(int c[7]){
    int s[7]; for(int i=0;i<7;i++) s[i]=c[i];
    for(int i=0;i<7;i++)for(int j=i+1;j<7;j++) if(s[j]<s[i]){int t=s[i];s[i]=s[j];s[j]=t;}
    for(int p=0;p<np;p++){
        int t[7]; for(int i=0;i<7;i++) t[i]=pl[p][i];
        for(int i=0;i<7;i++)for(int j=i+1;j<7;j++) if(t[j]<t[i]){int u=t[i];t[i]=t[j];t[j]=u;}
        int ok=1; for(int i=0;i<7;i++) if(t[i]!=s[i]){ok=0;break;}
        if(ok) return p;
    }
    return -1;
}
static void load_sol(const char*fn){
    FILE*f=fopen(fn,"r");
    if(!f){ fprintf(stderr,"load: cannot open\n"); return; }
    int v[14];
    while(1){
        int got=0;
        for(int i=0;i<14;i++){ if(fscanf(f,"%d",&v[i])==1) got++; else break; }
        if(got<14) break;
        int c[7]; for(int i=0;i<7;i++) c[i]=v[2*i+1]*N+v[2*i];
        int p=find_place(c);
        if(p<0) fprintf(stderr,"load: piece not found\n");
        else if(nbest<MAXP) bestsol[nbest++]=p;
    }
    fclose(f);
    fprintf(stderr,"loaded %d\n",nbest);
    unplace_all(); recompute();
    for(int i=0;i<nbest;i++) place(bestsol[i]);
}
