#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <time.h>

#define N 650

static int A[N][N];
static int64_t h[N];
static int x[N];
static int64_t E;
static uint64_t rs = 88172645463325252ULL;
static int bestx[N];
static int64_t bestE;
static const char *outpath = "best.txt";

static inline uint64_t rnd64(void){
    rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs;
}
static inline double rnd01(void){ return (double)(rnd64() >> 11) * (1.0/9007199254740992.0); }
static inline int rndint(int n){ return (int)(rnd64() % (uint64_t)n); }

static void build_A(void){
    memset(A,0,sizeof(A));
    for(int d=1; d<=N; d++){
        int L = N/d;
        for(int a=1;a<=L;a++){
            int *row = A[a*d-1];
            for(int b=1;b<=L;b++){
                row[b*d-1] += L - (a>b?a:b) + 1;
            }
        }
    }
}

static void set_energy(void){
    /* h[k] = sum_{j!=k} A[k][j] x[j] */
    for(int k=0;k<N;k++){
        int64_t s=0; const int *Ak=A[k];
        for(int j=0;j<N;j++) if(j!=k) s += (int64_t)Ak[j]*x[j];
        h[k]=s;
    }
    int64_t e=0;
    for(int k=0;k<N;k++) e += (int64_t)x[k]*h[k];
    for(int k=0;k<N;k++) e += A[k][k];
    E=e;
}

static inline int64_t delta(int k){ return -4LL*x[k]*h[k]; }

static inline void flip(int k){
    int xk = x[k];
    E += -4LL*xk*h[k];
    x[k] = -xk;
    int64_t s = 2LL*xk;
    int *Ak = A[k];
    for(int j=0;j<N;j++) h[j] -= s*Ak[j];
}

static int64_t energy_direct(void){
    int64_t e=0;
    for(int d=1; d<=N; d++){
        int64_t t=0;
        for(int i=d;i<=N;i+=d){ t+=x[i-1]; e+=t*t; }
    }
    return e;
}

static void save_best(void){
    FILE *f=fopen(outpath,"w");
    if(!f) return;
    for(int i=0;i<N;i++) fputc(bestx[i]>0?'+':'-', f);
    fputc('\n',f);
    fclose(f);
}

static void consider(void){
    if(E < bestE){
        bestE = E;
        memcpy(bestx,x,sizeof(x));
        save_best();
        printf("  new best E=%lld  (t=%.1f)\n",(long long)bestE, (double)clock()/CLOCKS_PER_SEC);
        fflush(stdout);
    }
}

static int descent(void){
    int nf=0;
    for(;;){
        int bk=-1; int64_t bd=0;
        for(int k=0;k<N;k++){ int64_t dk=delta(k); if(dk<bd){bd=dk;bk=k;} }
        if(bk<0) break;
        flip(bk); nf++;
    }
    return nf;
}

int main(int argc,char**argv){
    double tlimit = argc>1 ? atof(argv[1]) : 10.0;
    if(argc>2) rs = (uint64_t)strtoull(argv[2],0,10)*2654435761ULL + 12345ULL;
    double T0 = argc>3 ? atof(argv[3]) : 4000.0;
    double T1 = argc>4 ? atof(argv[4]) : 0.7;
    int sweeps = argc>5 ? atoi(argv[5]) : 2000;
    int ilsk   = argc>6 ? atoi(argv[6]) : 40;

    build_A();
    bestE = INT64_MAX/4;
    clock_t c0 = clock();
    int restart=0;
    while((double)clock()/CLOCKS_PER_SEC < tlimit){
        restart++;
        for(int k=0;k<N;k++) x[k] = (rnd64()&1)?1:-1;
        set_energy();
        /* annealing */
        double T=T0, cool=pow(T1/T0, 1.0/(sweeps>0?sweeps:1));
        for(int s=0;s<sweeps;s++){
            for(int r=0;r<N;r++){
                int k=rndint(N);
                int64_t dk = delta(k);
                if(dk<=0 || rnd01() < exp(-(double)dk/T)) flip(k);
            }
            T*=cool;
        }
        descent();
        consider();
        /* iterated local search */
        int64_t curE=E; int curx[N]; memcpy(curx,x,sizeof(x));
        for(int it=0; it<ilsk; it++){
            int kk = 2 + rndint(9);
            for(int t=0;t<kk;t++) flip(rndint(N));
            descent();
            consider();
            if(E <= curE){ curE=E; memcpy(curx,x,sizeof(x)); }
            else { memcpy(x,curx,sizeof(x)); E=curE; set_energy(); }
        }
    }
    /* final verification */
    memcpy(x,bestx,sizeof(x));
    printf("bestE=%lld  direct=%lld  restarts=%d\n",(long long)bestE,(long long)energy_direct(),restart);
    save_best();
    return 0;
}
