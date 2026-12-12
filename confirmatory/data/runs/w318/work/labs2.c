#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

#define N 178

static int a[N+2], C[N+2], dE[N+2], tabu[N+2];
static int E;

static uint64_t rs;
static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int m){ return (int)(rnd() % (uint64_t)m); }

static void initE(void){
    E = 0;
    for(int k=1;k<N;k++){
        int s=0;
        for(int i=1;i+k<=N;i++) s += a[i]*a[i+k];
        C[k]=s; E += s*s;
    }
}

static inline void compute_dE(void){
    for(int j=1;j<=N;j++){
        int aj=a[j], de=0;
        for(int k=1;k<N;k++){
            int s=0;
            if(j-k>=1) s += a[j-k];
            if(j+k<=N) s += a[j+k];
            int dc = -2*aj*s;
            de += (2*C[k]+dc)*dc;
        }
        dE[j]=de;
    }
}

static void apply_flip(int j){
    int aj=a[j];
    for(int k=1;k<N;k++){
        int s=0;
        if(j-k>=1) s += a[j-k];
        if(j+k<=N) s += a[j+k];
        int dc = -2*aj*s;
        E += (2*C[k]+dc)*dc;
        C[k] += dc;
    }
    a[j] = -a[j];
}

/* single tabu run of 'iters' steps from current a; returns best energy, writes best seq to bestA */
static int tabu_run(long iters, int tenMin, int tenSpan, int *bestA){
    for(int j=1;j<=N;j++) tabu[j]=0;
    int bestE = E;
    memcpy(bestA, a, sizeof(int)*(N+2));
    for(long it=1; it<=iters; it++){
        compute_dE();
        int bj=-1, bd=0;
        for(int j=1;j<=N;j++){
            if(tabu[j] > it && E + dE[j] >= bestE) continue;
            if(bj<0 || dE[j] < bd){ bj=j; bd=dE[j]; }
        }
        if(bj<0) bj = 1 + rndint(N);
        apply_flip(bj);
        tabu[bj] = it + tenMin + rndint(tenSpan);
        if(E < bestE){ bestE = E; memcpy(bestA, a, sizeof(int)*(N+2)); }
    }
    return bestE;
}

int main(int argc, char **argv){
    long iters = argc>1 ? atol(argv[1]) : 60000;
    int tenMin = argc>2 ? atoi(argv[2]) : 10;
    int tenSpan = argc>3 ? atoi(argv[3]) : 10;
    long seed = argc>4 ? atol(argv[4]) : 1;
    rs = (uint64_t)seed*2654435761ULL + 88172645463325252ULL;
    for(int i=0;i<10;i++) rnd();
    for(int i=1;i<=N;i++) a[i] = (rnd()&1)? 1 : -1;
    initE();
    int bestA[N+2];
    int bE = tabu_run(iters, tenMin, tenSpan, bestA);
    printf("ten=%d+%d seed=%ld iters=%ld bestE=%d\n", tenMin, tenSpan, seed, iters, bE);
    return 0;
}
