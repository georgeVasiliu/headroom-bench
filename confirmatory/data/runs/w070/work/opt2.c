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

static int bestx[N+1];
static long long bestE;

static void save_best(const char *fn, const int *xx, long long e){
    FILE *f=fopen(fn,"w");
    for(int i=1;i<=N;i++) fputc(xx[i]>0?'+':'-',f);
    fputc('\n',f);
    fclose(f);
    fprintf(stderr,"saved E=%lld score=%lld\n", e, 1000000000LL/e);
}

int main(int argc,char**argv){
    double tlimit = argc>1? atof(argv[1]) : 10.0;
    rs = argc>2? (uint64_t)strtoull(argv[2],0,10) : 12345;
    int Pmax = argc>3? atoi(argv[3]) : 8;      /* max perturbation flips */
    double thr = argc>4? atof(argv[4]) : 0.0;  /* accept worse local opt if E <= best + thr */
    const char *outp = argc>5? argv[5] : "/work/best_sol.txt";
    const char *seedf = argc>6? argv[6] : "";
    build();
    clock_t t0=clock();
    /* initial solution: SA+descent from random, a few tries */
    bestE=1LL<<60;
    for(int trial=0;trial<40;trial++){
        for(int i=1;i<=N;i++) x[i]=(xr()&1)?1:-1;
        compute_all();
        for(int s=0;s<60;s++){
            double TT=4.0*pow(0.02/4.0,(double)s/59);
            for(int it=0;it<N;it++){
                int k=1+rndn(N);
                long long dl=delta(k);
                if(dl<=0||urand()<exp(-(double)dl/TT)){ doflip(k); E+=dl; }
            }
        }
        descend();
        if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(int)*(N+1)); }
        if((double)(clock()-t0)/CLOCKS_PER_SEC > tlimit*0.25) break;
    }
    if(seedf[0]){
        FILE *f=fopen(seedf,"r");
        if(f){ char buf[4096]; size_t n=fread(buf,1,sizeof(buf)-1,f); buf[n]=0; fclose(f);
            int j=1;
            for(size_t i=0;i<n&&j<=N;i++){ if(buf[i]=='+') x[j++]=1; else if(buf[i]=='-') x[j++]=-1; }
            if(j==N+1){ compute_all(); descend(); if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(int)*(N+1)); } }
        }
    }
    save_best(outp,bestx,bestE);
    fprintf(stderr,"init bestE=%lld\n",bestE);
    long long iters=0, impr=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit){
        memcpy(x,bestx,sizeof(int)*(N+1));
        compute_all();
        int P=1+rndn(Pmax);
        for(int p=0;p<P;p++){ int k=1+rndn(N); long long dl=delta(k); doflip(k); E+=dl; }
        descend();
        iters++;
        if(E<bestE || (thr>0 && (double)E <= (double)bestE*(1.0+thr) && urand()<0.02)){
            bestE=E; memcpy(bestx,x,sizeof(int)*(N+1)); impr++;
            save_best(outp,bestx,bestE);
        }
    }
    fprintf(stderr,"done iters=%lld impr=%lld bestE=%lld score=%lld time=%.2f\n",iters,impr,bestE,1000000000LL/bestE,(double)(clock()-t0)/CLOCKS_PER_SEC);
    return 0;
}
