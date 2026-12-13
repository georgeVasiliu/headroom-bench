#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 20
static int L[N][N], inv[N][N];
static int pc[N][N];
static long total;
static inline int pcnt(int r1,int r2){
    int cnt=0;
    for(int s=0;s<N;s++){
        int t=L[r2][inv[r1][s]];
        if(t>s && L[r2][inv[r1][t]]==s) cnt++;
    }
    return cnt;
}
static long full(void){
    long s=0; for(int i=0;i<N;i++)for(int j=i+1;j<N;j++)s+=pcnt(i,j); return s;
}
static unsigned long rngs=88172645463325252ULL;
static inline unsigned long xr(void){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return rngs; }
static inline int rnd(int n){ return (int)(xr()%(unsigned long)n); }
int main(){
    for(int i=0;i<N;i++)for(int j=0;j<N;j++)L[i][j]=(i+j)%N;
    total=0;
    for(int i=0;i<N;i++)for(int j=0;j<N;j++)inv[i][L[i][j]]=j;
    for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){pc[i][j]=pcnt(i,j);total+=pc[i][j];}
    int cyc[N];
    for(long it=0;it<200000;it++){
        int r1=rnd(N),r2=rnd(N); if(r1==r2) continue;
        int c0=rnd(N),k=0,cur=c0;
        do{ cyc[k++]=cur; cur=inv[r1][L[r2][cur]]; }while(cur!=c0 && k<N);
        int lo=r1<r2?r1:r2, hi=r1<r2?r2:r1;
        long old=pc[lo][hi];
        for(int i=0;i<k;i++){int c=cyc[i]; int t=L[r1][c];L[r1][c]=L[r2][c];L[r2][c]=t;}
        for(int i=0;i<k;i++){int c=cyc[i]; inv[r1][L[r1][c]]=c; inv[r2][L[r2][c]]=c;}
        int nw=pcnt(r1,r2);
        total+=nw-old; pc[lo][hi]=nw;
        long fl=full();
        if(fl!=total){ printf("MISMATCH it %ld tracked %ld real %ld\n",it,total,fl);
            printf("r1 %d r2 %d k %d\n",r1,r2,k);
            // check latin
            for(int i=0;i<N;i++){int c[N]={0};for(int j=0;j<N;j++)c[L[i][j]]++; for(int s=0;s<N;s++)if(c[s]!=1)printf("row %d bad\n",i);}
            for(int j=0;j<N;j++){int c[N]={0};for(int i=0;i<N;i++)c[L[i][j]]++; for(int s=0;s<N;s++)if(c[s]!=1)printf("col %d bad\n",j);}
            return 1;}
    }
    printf("ok total %ld\n",total);
    return 0;
}
