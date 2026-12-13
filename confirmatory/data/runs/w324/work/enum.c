#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* enumerate reduced Latin squares of order n, report max intercalate count */
static int n;
static int L[12][12];
static long count_sq=0;
static long best=0;
static int bestL[12][12];

static long icount(void){
    long c=0;
    for(int a=0;a<n;a++)for(int b=a+1;b<n;b++){
        int sg[12];
        for(int k=0;k<n;k++) sg[L[a][k]]=L[b][k];
        for(int x=0;x<n;x++){ int y=sg[x]; if(y!=x&&sg[y]==x) c++; }
    }
    return c/2;
}

static int ok(int r,int c,int v){
    for(int j=0;j<c;j++) if(L[r][j]==v) return 0;
    for(int i=0;i<r;i++) if(L[i][c]==v) return 0;
    return 1;
}

static void rec(int r,int c){
    if(r==n){ count_sq++; long v=icount(); if(v>best){best=v; memcpy(bestL,L,sizeof(L));} return; }
    if(r==1 && c==0){ /* reduced: first row identity, first column identity */
    }
    for(int v=0;v<n;v++){
        if(r==0 && v!=c) continue;
        if(c==0 && v!=r) continue;
        if(!ok(r,c,v)) continue;
        L[r][c]=v;
        if(c+1<n) rec(r,c+1); else rec(r+1,0);
    }
}

int main(int argc,char**argv){
    n = argc>1?atoi(argv[1]):6;
    memset(L,0,sizeof(L));
    rec(0,0);
    printf("n=%d squares=%ld max=%ld\n",n,count_sq,best);
    for(int i=0;i<n;i++){ for(int j=0;j<n;j++) printf("%d ",bestL[i][j]); printf("\n"); }
    return 0;
}
