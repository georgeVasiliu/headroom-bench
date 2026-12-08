#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 650
#define MAXDIV 32
static int x[N+1];
static int M[N+1];
static int off[N+2];
static int S[5200];
static long long P[5200];
static int dv[N+1][MAXDIV];
static int ndv[N+1];
static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static long long computeE(void){
    long long e=0,xe=0;
    for(int d=1;d<=N;d++){
        int m=M[d]; int b=off[d]; long long t=0;
        for(int i=1;i<=m;i++){ t+=x[i*d]; e+=t*t; }
        for(int i=1;i<=m;i++){ }
    }
    for(int d=1;d<=N;d++){ int m=M[d]; int b=off[d]; long long t=0; for(int i=1;i<=m;i++){ xe+=(long long)S[b+i]*S[b+i]; } (void)t; }
    if(e!=xe) printf("MISMATCH S vs x: %lld %lld\n",e,xe);
    return xe;
}
int main(){
    off[1]=0;
    for(int d=1;d<=N;d++){ M[d]=N/d; if(d>1) off[d]=off[d-1]+M[d-1]+1; }
    for(int i=1;i<=N;i++) x[i]=(rnd()&1)?1:-1;
    for(int d=1;d<=N;d++){
        int m=M[d]; int b=off[d]; long long t=0,p=0;
        for(int i=1;i<=m;i++){ t+=x[i*d]; S[b+i]=(int)t; p+=t; P[b+i]=p; }
        P[b+0]=0;
    }
    for(int j=1;j<=N;j++) ndv[j]=0;
    for(int d=1;d<=N;d++) for(int i=d;i<=N;i+=d) dv[i][ndv[i]++]=d;
    long long E=computeE();
    for(int it=0;it<200000;it++){
        int j=1+(int)(rnd()%N); int dx=-2*x[j];
        long long delta=0; int nd=ndv[j]; int ks[MAXDIV];
        for(int q=0;q<nd;q++){ int d=dv[j][q]; int k=j/d; ks[q]=k; int b=off[d];
            long long sumS=P[b+M[d]]-P[b+k-1]; int cnt=M[d]-k+1;
            delta += 2*dx*sumS + 4LL*cnt; }
        if(delta<=0){
            x[j]+=dx; E+=delta;
            for(int q=0;q<nd;q++){ int d=dv[j][q]; int k=ks[q]; int b=off[d]; int m=M[d];
                for(int t=k;t<=m;t++){ S[b+t]+=dx; P[b+t]+=(long long)dx*(t-k+1); } }
        }
        if((it%20000)==0){ long long E2=computeE(); if(E2!=E){ printf("at it %d E %lld true %lld j %d\n",it,E,E2,j); return 1;} }
    }
    printf("ok E=%lld\n",E);
    return 0;
}
