#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <stdint.h>

#define NN 178
static int8_t a[NN];
static int32_t C[NN];   /* C[k], k=1..NN-1 used */
static int32_t E;
static int32_t D[NN];
static uint64_t rngs=0x123456789abcdefULL;
static inline uint64_t xr(void){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return rngs;}
static inline uint32_t rnd(uint32_t n){ return (uint32_t)((xr()>>11)%n); }

static void fullE(void){
    int k,i; int32_t e=0;
    for(k=1;k<NN;k++){ int32_t c=0; for(i=0;i+k<NN;i++) c+= (int32_t)a[i]*a[i+k]; C[k]=c; e+=c*c;}
    E=e;
}
/* compute delta E, store D[k] */
static inline int32_t delta(int i){
    int x2=-2*(int)a[i];
    int lo = i<NN-1-i ? i : NN-1-i;
    int32_t dE=0; int k;
    const int8_t*ap=a;
    for(k=1;k<=lo;k++){
        int t = ap[i-k]+ap[i+k];
        int d = x2*t;
        int nc = C[k]+d;
        dE += nc*nc - C[k]*C[k];
        D[k]=d;
    }
    for(k=lo+1;k<=i;k++){
        int d = x2*(int)ap[i-k];
        int nc=C[k]+d;
        dE += nc*nc - C[k]*C[k];
        D[k]=d;
    }
    for(k=lo+1;k<NN-i;k++){
        int d = x2*(int)ap[i+k];
        int nc=C[k]+d;
        dE += nc*nc - C[k]*C[k];
        D[k]=d;
    }
    return dE;
}
static inline void apply(int i){
    int k;
    a[i]=-a[i];
    if(i>0) for(k=1;k<=i;k++) C[k]+=D[k];
    if(NN-1-i>0) for(k=1;k<NN-i;k++) C[k]+=D[k];
}
/* apply using stored D but careful: D not valid beyond loops; recompute cleanly */
static inline void flip(int i){
    delta(i);
    int k;
    for(k=1;k<=i;k++) C[k]+=D[k];
    for(k=i+1;k<NN-i;k++) C[k]+=D[k];
    a[i]=-a[i];
}

static void save(const char*path){
    FILE*f=fopen(path,"w"); if(!f) return;
    for(int i=0;i<NN;i++) fputc(a[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
    FILE*g=fopen("/work/best_E.txt","w"); if(g){fprintf(g,"%d\n",E);fclose(g);}
}

int main(int argc,char**argv){
    long iters_per_run = argc>1? atol(argv[1]):2000000;
    long runs = argc>2? atol(argv[2]):1000;
    int L = argc>3? atoi(argv[3]):5000;
    if(argc>4) rngs = strtoull(argv[4],0,10)*2654435761ULL+12345;
    int32_t bestE=1<<30; int8_t best[NN];
    /* history for LAHC */
    int32_t *hist = malloc(sizeof(int32_t)*L);
    for(long r=0;r<runs;r++){
        for(int i=0;i<NN;i++) a[i]= (xr()&1)?1:-1;
        fullE();
        for(int v=0;v<L;v++) hist[v]=E;
        long v=0;
        for(long it=0; it<iters_per_run; it++){
            int i = rnd(NN);
            int32_t dE = delta(i);
            int32_t nE = E+dE;
            if(nE<=E || nE<=hist[v]){
                /* apply */
                int k; for(k=1;k<=i;k++) C[k]+=D[k];
                for(k=i+1;k<NN-i;k++) C[k]+=D[k];
                a[i]=-a[i]; E=nE;
            }
            if(E<bestE){bestE=E; memcpy(best,a,NN); save("/work/best_seq.txt"); printf("run %ld it %ld E=%d\n",r,it,E); fflush(stdout);}
            hist[v]=E;
            v++; if(v>=L) v=0;
        }
    }
    printf("final best E=%d\n",bestE);
    return 0;
}
