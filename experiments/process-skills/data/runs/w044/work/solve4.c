#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static int A[N+1][N+1];
static int x[N+1], xb[N+1];
static long long g[N+1], gain[N+1];
static long long Ecur;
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
static void save(const char* fn,const int*xx){ FILE*f=fopen(fn,"w"); for(int i=1;i<=N;i++) fputc(xx[i]==1?'+':'-',f); fputc('\n',f); fclose(f); }
int main(int argc,char**argv){
    double tlim=argc>1?atof(argv[1]):10.0;
    int seed=argc>2?atoi(argv[2]):1;
    int tmin=argc>3?atoi(argv[3]):8, tmax=argc>4?atoi(argv[4]):20;
    char fn[64]; sprintf(fn,"best_%d.txt",seed);
    rs^=(unsigned long long)seed*2654435761ULL+1234567ULL;
    buildA();
    clock_t t0=clock();
    long long best=1LL<<62; long long totit=0, restarts=0;
    static long long tabu[N+1];
    long long iter=0;
    while(1){
        for(int i=1;i<=N;i++) x[i]=(rnd()&1)?1:-1;
        computeGE();
        for(int i=1;i<=N;i++) tabu[i]=0;
        long long lastimp=0; long long locbest=Ecur;
        while(1){
            iter++; totit++;
            // find best move
            long long bg=1LL<<62; int bi=0;
            for(int i=1;i<=N;i++){
                if(tabu[i]>iter && Ecur+gain[i]>=best) continue; // aspiration: allow if beats global best
                if(gain[i]<bg){ bg=gain[i]; bi=i; }
            }
            if(!bi){ for(int i=1;i<=N;i++) if(gain[i]<bg){ bg=gain[i]; bi=i; } }
            Ecur+=gain[bi];
            flip(bi);
            tabu[bi]=iter+tmin+rndn(tmax-tmin+1);
            if(Ecur<best){ best=Ecur; memcpy(xb,x,sizeof(x)); save(fn,xb); lastimp=iter; }
            if(Ecur<locbest) locbest=Ecur;
            if(iter-lastimp>20000LL*N/650){ restarts++; break; }
            if((iter&1023)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>tlim) break;
        }
        if((double)(clock()-t0)/CLOCKS_PER_SEC>tlim) break;
    }
    printf("seed=%d iters=%lld restarts=%lld best=%lld\n",seed,totit,restarts,best);
    return 0;
}
