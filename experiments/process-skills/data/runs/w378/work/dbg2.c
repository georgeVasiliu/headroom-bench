#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define main sa_main
#include "sa.c"
#undef main
static long long truecount(void){
    int p2[N][N];
    for(int r=0;r<N;r++)for(int c=0;c<N;c++) p2[r][L[r][c]]=c;
    long long sc=0;
    for(int u=0;u<N;u++)for(int v=u+1;v<N;v++){int cc=0; for(int i=0;i<N;i++){int j=p2[u][L[v][i]]; if(L[v][j]==L[u][i]) cc++;} sc+=cc/2;}
    return sc;
}
int main(int argc,char**argv){
    FILE*f=fopen(argv[1],"r");
    for(int r=0;r<N;r++)for(int c=0;c<N;c++) fscanf(f,"%d",&L[r][c]);
    fclose(f); rebuildpos(); fullrecount(); rs=atoi(argv[2]);
    printf("start internal=%lld true=%lld\n",score,truecount());
    for(int it=0;it<12;it++){
        int r1=rndi(N),r2=rndi(N); if(r1==r2){it--;continue;}
        int ok=apply_rowmove(r1,r2);
        printf("it%d r1=%d r2=%d ok=%d internal=%lld true=%lld\n",it,r1,r2,ok,score,truecount());
        if(!ok) it--;
    }
    return 0;
}
