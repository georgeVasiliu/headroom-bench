#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 650
static int A[N+1][N+1];
static int x[N+1];
static long long g[N+1], gain[N+1];
static long long Ecur;
static unsigned long long rs=1234567ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static void buildA(void){
    for(int d=1;d<=N;d++){ int M=N/d;
        for(int a=1;a<=M;a++){ int ia=d*a;
            for(int b=1;b<=M;b++){ int mx=a>b?a:b; A[ia][d*b]+=M-mx+1; } } }
}
static long long recompute(void){
    long long s=0;
    for(int d=1;d<=N;d++){ long long t=0; for(int i=d;i<=N;i+=d){ t+=x[i]; s+=t*t; } }
    return s;
}
static void computeGE(void){
    for(int i=1;i<=N;i++){ long long s=0; for(int j=1;j<=N;j++) s+=(long long)A[i][j]*x[j]; g[i]=s; }
    long long E=0; for(int i=1;i<=N;i++) E+=(long long)x[i]*g[i]; Ecur=E;
    for(int i=1;i<=N;i++) gain[i]=-4LL*x[i]*g[i]+4LL*A[i][i];
}
static inline void flip(int i){
    int xi=x[i]; int *Ai=A[i];
    for(int j=1;j<=N;j++) g[j]-=2LL*Ai[j]*xi;
    x[i]=-xi;
    for(int j=1;j<=N;j++) gain[j]=-4LL*x[j]*g[j]+4LL*A[j][j];
}
int main(){
    buildA();
    for(int i=1;i<=N;i++) x[i]=(rnd()&1)?1:-1;
    computeGE();
    printf("start E=%lld recomp=%lld\n",Ecur,recompute());
    for(int t=0;t<1000;t++){
        int i=1+(int)(rnd()%N);
        long long g0=gain[i];
        Ecur+=gain[i]; flip(i);
        if(t%100==0){
            long long r=recompute();
            printf("t=%d Einc=%lld recomp=%lld gainWas=%lld\n",t,Ecur,r,g0);
        }
    }
    return 0;
}
