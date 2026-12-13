#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

#define N 178

static int a[N+2], C[N+2], dE[N+2], tabu[N+2];
static int E;

static uint64_t rs = 88172645463325252ULL;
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

/* energy delta for flipping each position */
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

/* returns best energy found; bestA filled */
static int tabu_run(long iters, int tenMin, int tenSpan, int *bestA){
    for(int j=1;j<=N;j++) tabu[j]=0;
    int bestE = E;
    memcpy(bestA, a, sizeof(int)*(N+2));
    for(long it=1; it<=iters; it++){
        compute_dE();
        int bj=-1, bd=0;
        for(int j=1;j<=N;j++){
            int allowed = (tabu[j] <= it) || (E + dE[j] < bestE);
            if(!allowed) continue;
            if(bj<0 || dE[j] < bd){ bj=j; bd=dE[j]; }
        }
        if(bj<0){ /* all tabu: pick least */
            bj = 1 + rndint(N);
        }
        apply_flip(bj);
        tabu[bj] = it + tenMin + rndint(tenSpan);
        if(E < bestE){
            bestE = E;
            memcpy(bestA, a, sizeof(int)*(N+2));
            fprintf(stderr, "  new best E=%d it=%ld\n", bestE, it);
        }
    }
    return bestE;
}

static void set_legendre(int p){
    /* Legendre sequence of length p-1, rotated by 1: a_i = chi(i) with chi Legendre symbol mod p */
    int *chi = calloc(p, sizeof(int));
    for(int x=1;x<p;x++) chi[(long long)x*x%p] = 1;
    for(int i=1;i<=N;i++) a[i] = chi[i] ? 1 : -1;
    /* set a[0]-ish unused */
    free(chi);
}

int main(int argc, char **argv){
    long total_iters = argc>1 ? atol(argv[1]) : 1000000;
    if(argc>2) rs = (uint64_t)atoll(argv[2])*2654435761ULL + 12345ULL;
    int bestA[N+2];
    int gBest = 1<<30;
    memcpy(bestA, a, sizeof(int)*(N+2));
    long chunk = argc>3 ? atol(argv[3]) : 200000;
    int run=0;
    long done=0;
    while(done < total_iters){
        run++;
        /* random start */
        for(int i=1;i<=N;i++) a[i] = (rnd()&1)? 1 : -1;
        if(run==1) set_legendre(179);
        initE();
        int tenMin = 3 + rndint(10);
        int tenSpan = 5 + rndint(15);
        int bE = tabu_run(chunk, tenMin, tenSpan, bestA);
        if(bE < gBest){
            gBest = bE;
            FILE *f=fopen("/work/best.txt","w");
            for(int i=1;i<=N;i++) fputc(bestA[i]>0?'+':'-', f);
            fputc('\n', f); fclose(f);
            fprintf(stderr, "GBEST E=%d run=%d tenure=%d+%d\n", gBest, run, tenMin, tenSpan);
        }
        done += chunk;
    }
    printf("gBest=%d\n", gBest);
    return 0;
}
