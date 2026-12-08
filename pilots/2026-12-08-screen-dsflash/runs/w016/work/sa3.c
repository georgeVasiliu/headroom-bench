#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifndef NVAL
#define NVAL 33
#endif
#define N NVAL
#define NP (N*(N-1)/2)
#define DY (2*N+1)
#define MAXPAIR (N*N)

typedef struct {
    int p[N];
    int cnt[N][2*N+1];
    int distinct;
    int coll[MAXPAIR];
    int ncoll;
    int since;
} St;

static unsigned long long rng_state;
static inline unsigned long long xr(void){
    unsigned long long x = rng_state;
    x ^= x << 13; x ^= x >> 7; x ^= x << 17;
    rng_state = x; return x;
}
static inline int rnd(int n){ return (int)(xr() % (unsigned)n); }
static inline double rndd(void){ return (double)(xr()>>11) * (1.0/9007199254740992.0); }

static void rebuild(St *s){
    int a,b,n=0;
    for(a=0;a<N;a++){
        int pa=s->p[a];
        for(b=a+1;b<N;b++){
            int dx=b-a;
            if(s->cnt[dx][s->p[b]-pa+N] > 1) s->coll[n++]=a*N+b;
        }
    }
    s->ncoll=n; s->since=0;
}

static void load_from(St *s, const int *q){
    int i; for(i=0;i<N;i++) s->p[i]=q[i];
    memset(s->cnt,0,sizeof(s->cnt));
    s->distinct=0;
    int a,b;
    for(a=0;a<N;a++) for(b=a+1;b<N;b++){
        int dx=b-a, dy=s->p[b]-s->p[a]+N;
        if(s->cnt[dx][dy]==0) s->distinct++;
        s->cnt[dx][dy]++;
    }
    rebuild(s);
}

static void init_st(St *s){
    int i; int q[N];
    for(i=0;i<N;i++) q[i]=i+1;
    for(i=N-1;i>0;i--){ int j=rnd(i+1); int t=q[i]; q[i]=q[j]; q[j]=t; }
    load_from(s,q);
}

static int best_distinct=0;
static St best_st;
static const char *outpath = "/work/best_found.txt";

static void save_if_best(St *s){
    if(s->distinct > best_distinct){
        best_distinct = s->distinct;
        best_st = *s;
        FILE *f = fopen(outpath,"w");
        int i;
        for(i=0;i<N;i++) fprintf(f, "%d ", s->p[i]);
        fprintf(f, "\n");
        fclose(f);
        fprintf(stderr, "new best %d\n", best_distinct);
        fflush(stderr);
    }
}

static inline int do_swap(St *s, int a, int b){
    int ai[2*N], bi[2*N]; int na=0;
    int i;
    for(i=0;i<N;i++){
        if(i==a) continue;
        int lo = i<a?i:a, hi = i<a?a:i;
        ai[na]=lo; bi[na]=hi; na++;
    }
    for(i=0;i<N;i++){
        if(i==b) continue;
        int lo = i<b?i:b, hi = i<b?b:i;
        if(lo==a||hi==a) continue;
        ai[na]=lo; bi[na]=hi; na++;
    }
    for(i=0;i<na;i++){
        int dx=bi[i]-ai[i], dy=s->p[bi[i]]-s->p[ai[i]]+N;
        if(--s->cnt[dx][dy]==0) s->distinct--;
    }
    int t=s->p[a]; s->p[a]=s->p[b]; s->p[b]=t;
    for(i=0;i<na;i++){
        int dx=bi[i]-ai[i], dy=s->p[bi[i]]-s->p[ai[i]]+N;
        if(s->cnt[dx][dy]++==0) s->distinct++;
    }
    return s->distinct;
}

int main(int argc, char **argv){
    long rounds = argc>1? atol(argv[1]) : 100;
    double T0 = argc>2? atof(argv[2]) : 0.8;
    double T1 = argc>3? atof(argv[3]) : 0.05;
    long seed = argc>4? atol(argv[4]) : 12345;
    long L = argc>5? atol(argv[5]) : 100000;
    int REB = argc>6? atoi(argv[6]) : 64;
    int MODE = argc>7? atoi(argv[7]) : 8;
    if(argc>8) outpath = argv[8];
    rng_state = (unsigned long long)seed*2862933555777941757ULL + 3037000493ULL;
    if(!rng_state) rng_state=88172645463325252ULL;

    double *Tarr = malloc(sizeof(double)*(size_t)L);
    { long k; for(k=0;k<L;k++) Tarr[k] = T0 * pow(T1/T0, (double)k/(double)L); }
    int acc[64];
    double Tlast = -1;
    long tbl_update = 512;

    St s;
    long round;
    for(round=0; round<rounds; round++){
        init_st(&s);
        long k;
        for(k=0;k<L;k++){
            if(k % tbl_update == 0 || Tlast<0){
                double T = Tarr[k]; Tlast=T;
                int d; for(d=1;d<64;d++){ double v = exp(-(double)d/T)*65536.0; acc[d] = v>65536.0?65536:(int)v; }
            }
            int a,b;
            int mode = (int)(xr()%16);
            if(mode<MODE && s.ncoll>0){
                int e = s.coll[rnd(s.ncoll)];
                int i=e/N, j=e%N;
                a = (xr()&1)? i : j;
                b = rnd(N);
                if(a==b) continue;
            } else {
                a = rnd(N); b = rnd(N);
                if(a==b) continue;
            }
            int prev = s.distinct;
            int now = do_swap(&s,a,b);
            s.since++;
            int d = prev - now;
            int ok = 1;
            if(d>0){
                if(d>=64) ok=0; else ok = ((int)(xr()&0xFFFF) < acc[d]);
            }
            if(!ok){ do_swap(&s,a,b); s.since++; }
            else save_if_best(&s);
            if(s.since>=REB) rebuild(&s);
            if(best_distinct>=NP) break;
        }
        save_if_best(&s);
        if(best_distinct>=NP){ fprintf(stderr,"PERFECT\n"); break; }
    }
    printf("BEST %d\n", best_distinct);
    return 0;
}
