#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define main sa_main
#include "sa.c"
#undef main
int main(int argc,char**argv){
    FILE*f=fopen(argv[1],"r");
    for(int r=0;r<N;r++)for(int c=0;c<N;c++) fscanf(f,"%d",&L[r][c]);
    fclose(f); rebuildpos(); fullrecount();
    long long truescore=score; rs=999;
    int bad=0;
    for(int it=0;it<200000;it++){
        unsigned long long t=rnd()%100000ULL;
        if(t<500) transpose();
        else if(t<700) symmove();
        else { int r1=rndi(N),r2=rndi(N); if(r1==r2) continue; if(!apply_rowmove(r1,r2)) continue;
               long long v=-1000000; if(!(score>=v)) undo_rowmove(r1,r2); }
        /* check */
        int ok=1;
        for(int r=0;r<N;r++){int s[N]={0}; for(int c=0;c<N;c++) s[L[r][c]]++; for(int z=0;z<N;z++) if(s[z]!=1) ok=0;}
        for(int c=0;c<N;c++){int s[N]={0}; for(int r=0;r<N;r++) s[L[r][c]]++; for(int z=0;z<N;z++) if(s[z]!=1) ok=0;}
        long long sc=0; int p2[N][N];
        for(int r=0;r<N;r++)for(int c=0;c<N;c++) p2[r][L[r][c]]=c;
        for(int u=0;u<N;u++)for(int v=u+1;v<N;v++){int cc=0; for(int i=0;i<N;i++){int j=p2[u][L[v][i]]; if(L[v][j]==L[u][i]) cc++;} sc+=cc/2;}
        if(!ok){printf("NOT LATIN at it=%d\n",it);bad++;break;}
        if(sc!=score){printf("SCORE MISMATCH it=%d internal=%lld true=%lld\n",it,score,sc);bad++;break;}
    }
    printf("done bad=%d final=%lld\n",bad,score);
    return 0;
}
