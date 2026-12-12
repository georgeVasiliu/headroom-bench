#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>

#define N 178

static int a[N+2], C[N+2], dc[N+2];
static int E;

static uint64_t rs;
static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int m){ return (int)(rnd() % (uint64_t)m); }
static inline double rndd(void){ return (double)(rnd()>>11) * (1.0/9007199254740992.0); }

static void initE(void){
    E = 0;
    for(int k=1;k<N;k++){
        int s=0;
        for(int i=1;i+k<=N;i++) s += a[i]*a[i+k];
        C[k]=s; E += s*s;
    }
}

static inline int delta_store(int j){
    int aj=a[j], de=0;
    for(int k=1;k<N;k++){
        int s=0;
        if(j-k>=1) s += a[j-k];
        if(j+k<=N) s += a[j+k];
        int d = -2*aj*s;
        dc[k]=d;
        de += (2*C[k]+d)*d;
    }
    return de;
}

static inline void apply_stored(int j){
    int de=0;
    for(int k=1;k<N;k++){ de += (2*C[k]+dc[k])*dc[k]; C[k]+=dc[k]; }
    E += de;
    a[j] = -a[j];
}

static int bestA[N+2], gBest;

static void save(int *seq, int e){
    FILE *f=fopen("/work/best.txt","w");
    for(int i=1;i<=N;i++) fputc(seq[i]>0?'+':'-', f);
    fputc('\n', f); fclose(f);
    fprintf(stderr,"SAVED E=%d\n", e);
}

int main(int argc, char **argv){
    long steps = argc>1 ? atol(argv[1]) : 1000000;
    long seed  = argc>2 ? atol(argv[2]) : 1;
    double T0  = argc>3 ? atof(argv[3]) : 300.0;
    double Tmin= argc>4 ? atof(argv[4]) : 0.5;
    rs = (uint64_t)seed*2654435761ULL + 88172645463325252ULL;
    for(int i=0;i<20;i++) rnd();
    for(int i=1;i<=N;i++) a[i] = (rnd()&1)? 1 : -1;
    initE();
    gBest = E; memcpy(bestA,a,sizeof(int)*(N+2));
    int nlev = argc>5 ? atoi(argv[5]) : 200;
    long perLevel = steps / nlev; if(perLevel<1) perLevel=1;
    double alpha = pow(Tmin/T0, 1.0/(double)nlev);
    double T = T0;
    long s=0;
    for(int lev=0; lev<nlev; lev++){
        double invT = 1.0/T;
        for(long q=0;q<perLevel;q++){
            s++;
            int j = 1 + rndint(N);
            int de = delta_store(j);
            if(de <= 0){ apply_stored(j); }
            else if(rndd() < exp(-(double)de*invT)){ apply_stored(j); }
            if(E < gBest){ gBest = E; memcpy(bestA,a,sizeof(int)*(N+2)); save(bestA,gBest); }
        }
        T *= alpha;
    }
    printf("steps=%ld seed=%ld T0=%.1f Tmin=%.2f nlev=%d bestE=%d\n", steps, seed, T0, Tmin, nlev, gBest);
    return 0;
}
