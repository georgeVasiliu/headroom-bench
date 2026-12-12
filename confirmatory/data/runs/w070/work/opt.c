#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <time.h>

#define N 650

static int x[N+1];
static int M[N+1];
static int S[N+1][N+1];
static int T[N+1][N+1];
static int divs[N+1][32];
static int ndiv[N+1];
static long long E;

static uint64_t rs = 88172645463325252ULL;
static inline uint64_t xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double urand(void){ return (double)(xr()>>11) * (1.0/9007199254740992.0); }
static inline int rndn(int n){ return (int)(xr()%(uint64_t)n); }

static void build(void){
    for(int d=1;d<=N;d++) M[d]=N/d;
    for(int d=1;d<=N;d++) for(int i=d;i<=N;i+=d) divs[i][ndiv[i]++]=d;
}

static void compute_all(void){
    E=0;
    for(int d=1;d<=N;d++){
        int s=0;
        for(int m=1;m<=M[d];m++){ s+=x[m*d]; S[d][m]=s; }
        int t=0;
        for(int m=M[d];m>=1;m--){ t+=S[d][m]; T[d][m]=t; }
        for(int m=1;m<=M[d];m++) E+=(long long)S[d][m]*S[d][m];
    }
}

static inline long long delta(int k){
    long long dl=0; int xk=x[k];
    for(int i=0;i<ndiv[k];i++){
        int d=divs[k][i]; int t=k/d;
        dl += -4LL*xk*T[d][t] + 4LL*(M[d]-t+1);
    }
    return dl;
}

static inline void doflip(int k){
    int xk=x[k];
    for(int i=0;i<ndiv[k];i++){
        int d=divs[k][i]; int t=k/d;
        int cnt=M[d]-t+1;
        for(int m=1;m<t;m++) T[d][m]-=2*xk*cnt;
        for(int m=t;m<=M[d];m++){ S[d][m]-=2*xk; T[d][m]-=2*xk*(M[d]-m+1); }
    }
    x[k]=-xk;
}

static void descend(void){
    for(;;){
        long long best=0; int bk=-1;
        for(int k=1;k<=N;k++){
            long long dl=delta(k);
            if(dl<best){ best=dl; bk=k; }
        }
        if(bk<0) break;
        doflip(bk); E+=best;
    }
}

static void save_best(const char *fn, long long e){
    FILE *f=fopen(fn,"w");
    for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f);
    fputc('\n',f);
    fclose(f);
    fprintf(stderr,"saved E=%lld score=%lld\n", e, 1000000000LL/e);
}

int main(int argc,char**argv){
    double tlimit = argc>1? atof(argv[1]) : 10.0;
    rs = argc>2? (uint64_t)strtoull(argv[2],0,10) : 12345;
    int initmode = argc>3? atoi(argv[3]) : 0;
    double T0 = argc>4? atof(argv[4]) : 4.0;
    double T1 = argc>5? atof(argv[5]) : 0.02;
    int sweeps = argc>6? atoi(argv[6]) : 60;
    const char *outp = argc>7? argv[7] : "/work/best_sol.txt";
    int mode = argc>8? atoi(argv[8]) : 0;
    build();
    clock_t t0=clock();
    long long bestE = 1LL<<60;
    long long restarts=0, sa_iters=0;
    if(mode==1){
        if(initmode==0){ for(int i=1;i<=N;i++) x[i]= (xr()&1)?1:-1; }
        else if(initmode==1){ for(int i=1;i<=N;i++) x[i]= (i&1)?1:-1; }
        else if(initmode==2){ for(int i=1;i<=N;i++) x[i]= (((i/2)&1)?1:-1); }
        else { for(int i=1;i<=N;i++) x[i]= (((i/3)&1)?1:-1); }
        compute_all();
        for(int s=0;s<sweeps;s++){
            double TT = T0*pow(T1/T0, (double)s/(sweeps-1));
            for(int it=0;it<N;it++){
                int k=1+rndn(N);
                long long dl=delta(k);
                if(dl<=0 || urand() < exp(-(double)dl/TT)){ doflip(k); E+=dl; }
                sa_iters++;
            }
            if((s&1023)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>tlimit) break;
        }
        descend();
        bestE=E; save_best(outp,E);
        fprintf(stderr,"mode1 done E=%lld score=%lld iters=%lld time=%.2f\n",bestE,1000000000LL/bestE,sa_iters,(double)(clock()-t0)/CLOCKS_PER_SEC);
        return 0;
    }
    while(1){
        if(initmode==0){ for(int i=1;i<=N;i++) x[i]= (xr()&1)?1:-1; }
        else if(initmode==1){ for(int i=1;i<=N;i++) x[i]= (i&1)?1:-1; }
        else if(initmode==2){ for(int i=1;i<=N;i++) x[i]= (((i/2)&1)?1:-1); }
        else { for(int i=1;i<=N;i++) x[i]= (((i/3)&1)?1:-1); }
        compute_all();
        restarts++;
        for(int s=0;s<sweeps;s++){
            double TT = T0*pow(T1/T0, (double)s/(sweeps-1));
            for(int it=0;it<N;it++){
                int k=1+rndn(N);
                long long dl=delta(k);
                if(dl<=0 || urand() < exp(-(double)dl/TT)){ doflip(k); E+=dl; }
                sa_iters++;
            }
        }
        descend();
        if(E<bestE){ bestE=E; save_best(outp,E); }
        if((double)(clock()-t0)/CLOCKS_PER_SEC > tlimit) break;
    }
    fprintf(stderr,"done restarts=%lld sa_iters=%lld bestE=%lld score=%lld time=%.2f\n",restarts,sa_iters,bestE,1000000000LL/bestE,(double)(clock()-t0)/CLOCKS_PER_SEC);
    return 0;
}
