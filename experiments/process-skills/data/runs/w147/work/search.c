#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <time.h>

#define N 650

static int A[N][N];
static signed char x[N];
static long long y[N];
static long long Ecur;

static unsigned long long rs;
static inline unsigned long long rnd64(void){
    rs ^= rs<<13; rs ^= rs>>7; rs ^= rs<<17; return rs;
}
static inline double rndu(void){ return (rnd64()>>11)*(1.0/9007199254740992.0); }

static long long energy_direct(const signed char *v){
    long long s=0;
    for(int d=1; d<=N; d++){
        long long t=0;
        for(int i=d;i<=N;i+=d){ t+=v[i-1]; s+=t*t; }
    }
    return s;
}

static void buildA(void){
    memset(A,0,sizeof(A));
    for(int d=1; d<=N; d++){
        int k=N/d;
        for(int a=1;a<=k;a++)for(int b=1;b<=k;b++){
            int mx = a>b?a:b;
            A[a*d-1][b*d-1] += k - mx + 1;
        }
    }
}

static void recompute_y(void){
    for(int i=0;i<N;i++){
        long long s=0;
        for(int j=0;j<N;j++) s += (long long)A[i][j]*x[j];
        y[i]=s;
    }
    Ecur=0;
    for(int i=0;i<N;i++) Ecur += y[i]*x[i];
}

static inline long long flipdelta(int i){
    // delta E when flipping x[i]
    return -4LL*x[i]*y[i] + 4LL*A[i][i];
}
static inline void doflip(int i, long long delta){
    Ecur += delta;
    int xi = x[i];
    const int *row = A[i];
    for(int j=0;j<N;j++) y[j] -= 2LL*xi*row[j];
    x[i] = -xi;
}

static long long bestE;
static signed char bestx[N];

static void save(const char* fn){
    FILE*f=fopen(fn,"w");
    for(int i=0;i<N;i++) fputc(x[i]>0?'+':'-',f);
    fputc('\n',f);
    fclose(f);
}

int main(int argc,char**argv){
    rs = 88172645463325252ULL;
    if(argc>1) rs ^= (unsigned long long)strtoull(argv[1],0,10)*0x9E3779B97F4A7C15ULL;
    if(!rs) rs=12345;
    buildA();
    // sanity check A vs direct
    for(int i=0;i<N;i++) x[i] = (rnd64()&1)?1:-1;
    recompute_y();
    if(Ecur != energy_direct(x)){ printf("MISMATCH %lld %lld\n",Ecur,energy_direct(x)); return 1; }
    printf("sanity ok E=%lld\n",Ecur);

    bestE = Ecur; memcpy(bestx,x,N);

    long long startE = Ecur;
    double T0 = 40.0, T1 = 0.35;
    int rounds = 2000;
    long long itersPerRound = 200000;
    for(int r=0;r<rounds;r++){
        double frac = (double)r/rounds;
        double T = T0*pow(T1/T0, frac);
        long long iters = itersPerRound;
        for(long long it=0; it<iters; it++){
            int i = (int)(rnd64() % N);
            long long d = flipdelta(i);
            if(d<=0 || rndu() < exp(-(double)d/T)){
                doflip(i,d);
                if(Ecur<bestE){ bestE=Ecur; memcpy(bestx,x,N); save("best.txt"); }
            }
        }
        if((r%50)==0){ printf("r=%d T=%.3f cur=%lld best=%lld\n",r,T,Ecur,bestE); fflush(stdout);}
    }
    memcpy(x,bestx,N); recompute_y();
    printf("FINAL best=%lld direct=%lld\n", bestE, energy_direct(x));
    save("best.txt");
    return 0;
}
