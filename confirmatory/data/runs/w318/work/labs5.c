#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <time.h>

#define N 178
#define OFF 200
#define SZ 512

static int a[N+2];
static int A2[SZ];              /* A2[OFF+i] = a[i], zero outside 1..N */
static int C[N+2], dE[N+2], tabu[N+2];
static int E;

static uint64_t rs;
static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int m){ return (int)(rnd() % (uint64_t)m); }

static int bestA[N+2], gBest;

static void sync_A(void){
    memset(A2,0,sizeof A2);
    for(int i=1;i<=N;i++) A2[OFF+i]=a[i];
}

static void initE(void){
    sync_A();
    E = 0;
    for(int k=1;k<N;k++){
        int s=0;
        for(int i=1;i+k<=N;i++) s += a[i]*a[i+k];
        C[k]=s; E += s*s;
    }
}

static void save(void){
    FILE *f=fopen("/work/best.txt","w");
    for(int i=1;i<=N;i++) fputc(bestA[i]>0?'+':'-', f);
    fputc('\n', f); fclose(f);
    f=fopen("/work/solution.txt","w");
    for(int i=1;i<=N;i++) fputc(bestA[i]>0?'+':'-', f);
    fputc('\n', f); fclose(f);
    fprintf(stderr,"SAVED E=%d MF=%.3f\n", gBest, 15842.0/gBest);
}

/* vectorizable: loop over k outer, j inner */
static inline void compute_dE_all(void){
    for(int j=1;j<=N;j++) dE[j]=0;
    for(int k=1;k<N;k++){
        int c2 = 2*C[k];
        const int *lo = A2 + OFF - k;
        const int *hi = A2 + OFF + k;
        for(int j=1;j<=N;j++){
            int s = lo[j] + hi[j];
            int d = -2*a[j]*s;
            dE[j] += (c2 + d)*d;
        }
    }
}

static inline void apply_flip(int j){
    int aj=a[j];
    for(int k=1;k<N;k++){
        int s = A2[OFF+j-k] + A2[OFF+j+k];
        int d = -2*aj*s;
        E += (2*C[k]+d)*d;
        C[k] += d;
    }
    a[j]=-aj;
    A2[OFF+j]=-aj;
}

static inline void check_best(void){
    if(E < gBest){ gBest=E; memcpy(bestA,a,sizeof(int)*(N+2)); save(); }
}

static int tabu_run(long iters, int tenMin, int tenSpan){
    for(int j=1;j<=N;j++) tabu[j]=0;
    int bestE=E;
    for(long it=1; it<=iters; it++){
        compute_dE_all();
        int bj=-1, bd=0;
        for(int j=1;j<=N;j++){
            if(tabu[j] > it && E+dE[j] >= bestE) continue;
            if(bj<0 || dE[j] < bd){ bj=j; bd=dE[j]; }
        }
        if(bj<0) bj = 1+rndint(N);
        apply_flip(bj);
        tabu[bj] = it + tenMin + rndint(tenSpan);
        if(E<bestE){ bestE=E; check_best(); }
    }
    return bestE;
}

int main(int argc, char **argv){
    /* usage: labs5 seconds seed tenMin tenSpan mode */
    double secs = argc>1?atof(argv[1]):10.0;
    long seed = argc>2?atol(argv[2]):1;
    int tenMin = argc>3?atoi(argv[3]):5;
    int tenSpan= argc>4?atoi(argv[4]):10;
    int mode   = argc>5?atoi(argv[5]):0;
    rs=(uint64_t)seed*2654435761ULL+88172645463325252ULL;
    for(int i=0;i<20;i++) rnd();
    FILE *f=fopen("/work/best.txt","r");
    int have=0;
    if(f){
        char buf[4096];
        if(fgets(buf,sizeof buf,f)){
            int n=0;
            for(char *p=buf;*p&&n<N;p++){ if(*p=='+')a[++n]=1; else if(*p=='-')a[++n]=-1; }
            if(n==N) have=1;
        }
        fclose(f);
    }
    if(!have) for(int i=1;i<=N;i++) a[i]=(rnd()&1)?1:-1;
    initE();
    gBest=E; memcpy(bestA,a,sizeof(int)*(N+2));
    clock_t t0=clock();
    long total=0;
    int run=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < secs){
        run++;
        if(run>1 || !have){ for(int i=1;i<=N;i++) a[i]=(rnd()&1)?1:-1; initE(); }
        if(mode==1 && run>1){
            /* start from best with random perturbation */
            memcpy(a,bestA,sizeof(int)*(N+2)); initE();
            int q=2+rndint(6);
            for(int t=0;t<q;t++) apply_flip(1+rndint(N));
        }
        long chunk = 200000;
        total += chunk;
        tabu_run(chunk, tenMin, tenSpan);
    }
    printf("bestE=%d MF=%.3f runs=%d\n", gBest, 15842.0/gBest, run);
    return 0;
}
