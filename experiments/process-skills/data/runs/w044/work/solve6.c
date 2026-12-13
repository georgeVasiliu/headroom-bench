#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static int A[N+1][N+1];
static int x[N+1], xb[N+1], xs[N+1];
static long long g[N+1], gs[N+1], gain[N+1];
static long long Ecur, Es;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndn(int n){ return (int)(rnd()%(unsigned)n); }
static void buildA(void){
    for(int d=1;d<=N;d++){ int M=N/d;
        for(int a=1;a<=M;a++){ int ia=d*a;
            for(int b=1;b<=M;b++){ int mx=a>b?a:b; A[ia][d*b]+=M-mx+1; } } }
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
static void fixE(void){ long long E=0; for(int i=1;i<=N;i++) E+=(long long)x[i]*g[i]; Ecur=E; }
static void save(const char* fn){ FILE*f=fopen(fn,"w"); for(int i=1;i<=N;i++) fputc(x[i]==1?'+':'-',f); fputc('\n',f); fclose(f); }
static int order[N+1];
static void pass1(void){
    for(;;){ int imp=0;
        for(int i=1;i<=N;i++) order[i]=i;
        for(int i=N;i>1;i--){ int k=1+rndn(i); int t=order[i];order[i]=order[k];order[k]=t; }
        for(int t=1;t<=N;t++){ int i=order[t]; if(gain[i]<0){ Ecur+=gain[i]; flip(i); imp=1; } }
        if(!imp) break; }
}
static int pass2(void){
    int any=0;
    for(int rep=0;rep<60;rep++){
        long long bg=0; int bi=0,bj=0;
        for(int i=1;i<=N;i++){ long long gi=gain[i]; int *Ai=A[i];
            for(int j=i+1;j<=N;j++){ long long d=gi+gain[j]+8LL*Ai[j]*x[i]*x[j]; if(d<bg){bg=d;bi=i;bj=j;} } }
        if(!bi) break;
        Ecur+=gain[bi]; flip(bi); Ecur+=gain[bj]; flip(bj);
        any=1; pass1();
    }
    return any;
}
static void descend(void){ for(;;){ pass1(); if(!pass2()) break; } }
int main(int argc,char**argv){
    double tlim=argc>1?atof(argv[1]):10.0;
    int seed=argc>2?atoi(argv[2]):1;
    int kickmax=argc>3?atoi(argv[3]):8;
    long long thr=argc>4?atoll(argv[4]):0;
    const char* inf=argc>5?argv[5]:"";
    char out[64]; sprintf(out,"p_%d.txt",seed);
    rs^=(unsigned long long)seed*2654435761ULL+1234567ULL;
    buildA();
    FILE*fi=fopen(inf,"r"); int ok=0;
    if(fi){ int c,k=0; while((c=fgetc(fi))!=EOF&&k<N){ if(c=='+'){x[++k]=1;} else if(c=='-'){x[++k]=-1;} } fclose(fi); ok=(k==N); }
    if(!ok) for(int i=1;i<=N;i++) x[i]=(rnd()&1)?1:-1;
    computeGE();
    long long best=Ecur; memcpy(xb,x,sizeof(x)); save(out);
    clock_t t0=clock();
    long long rounds=0, since=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC<tlim){
        rounds++;
        memcpy(xs,x,sizeof(x)); memcpy(gs,g,sizeof(g)); Es=Ecur;
        int k=1+rndn(kickmax);
        for(int t=0;t<k;t++) flip(1+rndn(N));
        fixE();
        descend();
        if(Ecur<best){ best=Ecur; memcpy(xb,x,sizeof(x)); save(out); since=0; }
        else since++;
        if(Ecur<=Es+thr){}
        else { memcpy(x,xs,sizeof(x)); memcpy(g,gs,sizeof(g)); Ecur=Es; for(int j=1;j<=N;j++) gain[j]=-4LL*x[j]*g[j]+4LL*A[j][j]; }
        if(since>250){
            since=0;
            memcpy(x,xb,sizeof(x)); computeGE();
            int k2=5+rndn(25);
            for(int t=0;t<k2;t++) flip(1+rndn(N));
            fixE();
            descend();
            if(Ecur<best){ best=Ecur; memcpy(xb,x,sizeof(x)); save(out); }
        }
    }
    printf("seed=%d kick=%d thr=%lld rounds=%lld best=%lld\n",seed,kickmax,thr,rounds,best);
    return 0;
}
