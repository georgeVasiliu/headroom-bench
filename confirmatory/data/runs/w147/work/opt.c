#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>

#define N 650
static int A[N][N];
static signed char x[N], bestx[N];
static long long y[N], del[N], Ecur;
static int tabu[N];
static long long bestE;
static double bestAlpha, bestPhi;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd64(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndn(int n){ return (int)(rnd64()%(unsigned)n); }

static long long evalE(const signed char*v){
    long long s=0;
    for(int d=1; d<=N; d++){ long long t=0; for(int i=d;i<=N;i+=d){ t+=v[i-1]; s+=t*t; } }
    return s;
}
static void buildA(void){
    memset(A,0,sizeof(A));
    for(int d=1; d<=N; d++){ int k=N/d;
        for(int a=1;a<=k;a++)for(int b=1;b<=k;b++){ int mx=a>b?a:b; A[a*d-1][b*d-1]+= k-mx+1; } }
}
static void recompute(void){
    for(int i=0;i<N;i++){ long long s=0; for(int j=0;j<N;j++) s+=(long long)A[i][j]*x[j]; y[i]=s; }
    Ecur=0; for(int i=0;i<N;i++){ del[i]=-4LL*x[i]*y[i]+4LL*A[i][i]; Ecur+=y[i]*x[i]; }
}
static inline void doflip(int i){
    Ecur+=del[i]; int xi=x[i]; const int*row=A[i];
    for(int j=0;j<N;j++) y[j]-=2LL*xi*row[j];
    x[i]=-xi;
    for(int j=0;j<N;j++) if(j!=i) del[j]+=8LL*xi*x[j]*row[j];
    del[i]=-4LL*x[i]*y[i]+4LL*A[i][i];
}
static void savebest(void){
    FILE*f=fopen("best.txt","w"); for(int i=0;i<N;i++) fputc(bestx[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
}
static void note(long long e){ if(e<bestE){ bestE=e; memcpy(bestx,x,N); savebest(); } }

static void tabu_run(long long iters, int tenureBase){
    recompute(); for(int i=0;i<N;i++) tabu[i]=0;
    for(long long it=0; it<iters; it++){
        int bi=-1; long long bd=0;
        for(int j=0;j<N;j++){
            if(tabu[j]>it && !(Ecur+del[j]<bestE)) continue;
            if(bi<0||del[j]<bd){ bd=del[j]; bi=j; }
        }
        if(bi<0) for(int j=0;j<N;j++) if(bi<0||del[j]<bd){ bd=del[j]; bi=j; }
        doflip(bi); tabu[bi]=(int)(it+tenureBase+rndn(tenureBase));
        if(Ecur<bestE){ bestE=Ecur; memcpy(bestx,x,N); savebest(); }
    }
}

int main(int argc,char**argv){
    int P = argc>1?atoi(argv[1]):32;
    buildA();
    bestE=(long long)1e18;
    // coarse scan
    double lo=0.25, hi=0.75, step=1e-4;
    for(int pass=0; pass<3; pass++){
        double blo=bestAlpha, bhi=bestAlpha;
        for(double al=lo; al<=hi+1e-12; al+=step){
            for(int p=0;p<P;p++){
                double phi=(double)p/P;
                for(int i=1;i<=N;i++) x[i-1] = cos(2*M_PI*(al*i+phi))>=0?1:-1;
                long long e=evalE(x);
                if(e<bestE){ bestE=e; memcpy(bestx,x,N); bestAlpha=al; bestPhi=phi; }
            }
        }
        printf("pass %d: alpha=%.8f phi=%.6f E=%lld\n",pass,bestAlpha,bestPhi,bestE); fflush(stdout);
        savebest();
        if(pass==0){ lo=bestAlpha-2e-4; hi=bestAlpha+2e-4; step=2e-6; }
        else if(pass==1){ lo=bestAlpha-4e-6; hi=bestAlpha+4e-6; step=5e-8; }
    }
    printf("scan best E=%lld alpha=%.10f phi=%.6f\n",bestE,bestAlpha,bestPhi);
    // tabu phase seeded from best
    memcpy(x,bestx,N);
    for(int r=0;r<60;r++){
        if(r==0){ memcpy(x,bestx,N); }
        else if(r<40){ memcpy(x,bestx,N); int fl=3+rndn(15); for(int t=0;t<fl;t++) x[rndn(N)]*=-1; }
        else { for(int i=0;i<N;i++) x[i]=(rnd64()&1)?1:-1; }
        tabu_run(400000, 9);
        printf("tabu r=%d best=%lld\n",r,bestE); fflush(stdout);
    }
    printf("FINAL best=%lld direct=%lld\n",bestE,evalE(bestx));
    return 0;
}
