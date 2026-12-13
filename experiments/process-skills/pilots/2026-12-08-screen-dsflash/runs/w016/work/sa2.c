#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define N 33
#define NP 528
#define DY (2*N+1)
#define MAXPAIR 600

typedef struct {
    int p[N];
    int cnt[N][2*N+1];
    int distinct;
    int coll[MAXPAIR];   /* encoded i*N+j of colliding pairs */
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

static void init_st(St *s){
    int i;
    for(i=0;i<N;i++) s->p[i]=i+1;
    for(i=N-1;i>0;i--){ int j=rnd(i+1); int t=s->p[i]; s->p[i]=s->p[j]; s->p[j]=t; }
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

static int best_distinct;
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

static int expT[64]; /* expT[d] = exp(d/T) for d>=0 not used; use table for cost */
static double Tcur_d;

static inline int accept_delta(int d, double T){
    /* d = change in distinct (positive better) */
    if(d>=0) return 1;
    if(-d > 30) return 0;
    return rndd() < exp((double)d/T);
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

int main(int argc, char **argv){
    long rounds = argc>1? atol(argv[1]) : 1000;
    double T0 = argc>2? atof(argv[2]) : 0.8;
    double T1 = argc>3? atof(argv[3]) : 0.05;
    long seed = argc>4? atol(argv[4]) : 12345;
    long L = argc>5? atol(argv[5]) : 20000;
    if(argc>6) outpath = argv[6];
    rng_state = (unsigned long long)seed*2862933555777941757ULL + 3037000493ULL;
    if(!rng_state) rng_state=88172645463325252ULL;
    (void)expT; (void)Tcur_d;

    St s; init_st(&s);
    int round;
    for(round=0; round<(int)rounds; round++){
        init_st(&s);
        long k;
        for(k=0;k<L;k++){
            double T = T0 * pow(T1/T0, (double)k/(double)L);
            int a,b;
            int mode = (int)(xr()%16);
            if(mode<8 && s.ncoll>0){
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
            if(s.since>=32) rebuild(&s);
            if(!accept_delta(now-prev,T)){ do_swap(&s,a,b); s.since++; if(s.since>=32) rebuild(&s); }
            else save_if_best(&s);
        }
        save_if_best(&s);
        if(best_distinct>=NP){ fprintf(stderr,"PERFECT\n"); break; }
    }
    printf("BEST %d\n", best_distinct);
    return 0;
}
