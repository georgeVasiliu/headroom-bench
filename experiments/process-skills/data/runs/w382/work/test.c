#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#define N 178
#define KK (N-1)
#define WN (5*N)
static int a[N],W[WN],Mr[4*N],C[N]; static long long E;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static void syncall(void){ memset(W,0,sizeof(W)); memset(Mr,0,sizeof(Mr)); for(int i=0;i<N;i++){W[2*N+i]=a[i];Mr[2*N-i]=a[i];} }
static long long computeE(void){ long long e=0; for(int k=1;k<N;k++){int c=0;for(int i=0;i<N-k;i++)c+=a[i]*a[i+k];C[k]=c;e+=(long long)c*c;} return e;}
static inline long long flipdelta(int i){
    const int *pk=W+2*N+i,*mk=Mr+(2*N-i); int s1=0,s2=0;
    for(int k=1;k<N;k++){int t=pk[k]+mk[k]; s1+=C[k]*t; s2+=t*t;}
    return -4LL*W[2*N+i]*s1+4LL*s2;
}
static inline void doflip(int i,long long d){ const int *pk=W+2*N+i,*mk=Mr+(2*N-i); int ai=W[2*N+i];
    for(int k=1;k<N;k++){int t=pk[k]+mk[k]; C[k]-=2*ai*t;} a[i]=-ai;W[2*N+i]=-ai;Mr[2*N-i]=-ai;E+=d; }
int main(){
    for(int i=0;i<N;i++) a[i]=(xr()&1)?1:-1; syncall(); E=computeE();
    long long bad=0;
    for(int t=0;t<2000;t++){ int i=(int)(xr()%N); long long d=flipdelta(i); doflip(i,d);
        long long e2=computeE(); if(e2!=E){bad++; if(bad<3)printf("MISMATCH E=%lld recompute=%lld\n",E,e2); E=e2;} }
    printf("delta check bad=%lld\n",bad);
    /* steepest descent from random */
    int nrestart=300; long long sum=0, mn=LLONG_MAX; long long hist[8]={0};
    for(int r=0;r<nrestart;r++){
        for(int i=0;i<N;i++) a[i]=(xr()&1)?1:-1; syncall(); E=computeE();
        for(;;){ long long bd=0; int bi=-1;
            for(int i=0;i<N;i++){ long long d=flipdelta(i); if(d<bd){bd=d;bi=i;} }
            if(bi<0) break; doflip(bi,bd); }
        sum+=E; if(E<mn)mn=E; int b=E/250; if(b>7)b=7; hist[b]++;
    }
    printf("steepest descent: mean=%lld min=%lld\n",sum/nrestart,mn);
    for(int b=0;b<8;b++) printf(" [%d-%d]: %lld\n",b*250,b*250+249,hist[b]);
    return 0;
}
