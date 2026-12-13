#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 33
#define NP 528
#define DY (2*N+1)

typedef struct {
    int p[N];
    int cnt[N][2*N+1];
    int distinct;
} St;

static unsigned long long rng_state;
static inline unsigned long long xr(void){
    unsigned long long x = rng_state;
    x ^= x << 13; x ^= x >> 7; x ^= x << 17;
    rng_state = x; return x;
}
static inline int rnd(int n){ return (int)(xr() % (unsigned)n); }
static inline double rndd(void){ return (double)(xr()>>11) * (1.0/9007199254740992.0); }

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
}

static int best_distinct;
static St best_st;

/* swap positions a,b, return change in distinct */
static inline int do_swap(St *s, int a, int b){
    int ai[2*N], bi[2*N]; int na=0, nb=0;
    int i;
    for(i=0;i<N;i++){
        if(i==a) continue;
        int lo = i<a?i:a, hi = i<a?a:i;
        ai[na++]=lo; bi[na-1]=hi;
    }
    for(i=0;i<N;i++){
        if(i==b) continue;
        int lo = i<b?i:b, hi = i<b?b:i;
        if(lo==a||hi==a) continue; /* pair (a,b) handled */
        ai[na]=lo; bi[na]=hi; na++;
    }
    (void)nb;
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

static void save_if_best(St *s, const char *tag){
    if(s->distinct > best_distinct){
        best_distinct = s->distinct;
        best_st = *s;
        FILE *f = fopen("/work/best_found.txt","w");
        int i;
        for(i=0;i<N;i++) fprintf(f, "%d ", s->p[i]);
        fprintf(f, "\n");
        fclose(f);
        fprintf(stderr, "[%s] new best %d\n", tag, best_distinct);
        fflush(stderr);
    }
}

/* collect positions involved in a collision */
static int colliding_positions(St *s, int *out){
    int n=0; int a,b;
    static char mark[N];
    memset(mark,0,N);
    for(a=0;a<N;a++) for(b=a+1;b<N;b++){
        int dx=b-a, dy=s->p[b]-s->p[a]+N;
        if(s->cnt[dx][dy]>1){ if(!mark[a]){mark[a]=1;out[n++]=a;} if(!mark[b]){mark[b]=1;out[n++]=b;} }
    }
    return n;
}

int main(int argc, char **argv){
    long iters = argc>1? atol(argv[1]) : 1000000;
    double T0 = argc>2? atof(argv[2]) : 0.8;
    double T1 = argc>3? atof(argv[3]) : 0.06;
    long seed = argc>4? atol(argv[4]) : 12345;
    rng_state = (unsigned long long)seed*2862933555777941757ULL + 3037000493ULL;
    if(!rng_state) rng_state=88172645463325252ULL;
    int round;
    for(round=0; round<(int)iters; round++){
        St s; init_st(&s);
        long L = 20000;
        int k;
        double Tcur;
        for(k=0;k<L;k++){
            Tcur = T0 * pow(T1/T0, (double)k/(double)L);
            int a = rnd(N), b = rnd(N);
            if(a==b) continue;
            if(rnd(2)){ int t=a; a=b; b=t; }
            int prev = s.distinct;
            /* prefer colliding positions sometimes */
            if((xr()&3)==0){
                int buf[N]; int n = colliding_positions(&s, buf);
                if(n>0){ a = buf[rnd(n)]; b = rnd(N); if(a==b) continue; }
            }
            int now = do_swap(&s, a, b);
            int d = now - prev; /* >0 better */
            if(d >= 0) continue;
            if(rndd() < exp((double)d/Tcur)) continue;
            /* revert */
            do_swap(&s, a, b);
        }
        save_if_best(&s, "sa");
        if(best_distinct>=NP) { fprintf(stderr,"PERFECT\n"); break; }
    }
    printf("BEST %d\n", best_distinct);
    return 0;
}
