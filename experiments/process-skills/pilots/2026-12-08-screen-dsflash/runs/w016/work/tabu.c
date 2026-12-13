#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifndef NVAL
#define NVAL 33
#endif
#define N NVAL
#define NP (N*(N-1)/2)
#define MAXPAIR (N*N)

typedef struct {
    int p[N];
    int cnt[N][2*N+1];
    int distinct;
    int coll[MAXPAIR];
    int ncoll;
} St;

static unsigned long long rng_state;
static inline unsigned long long xr(void){
    unsigned long long x=rng_state; x^=x<<13; x^=x>>7; x^=x<<17; rng_state=x; return x;
}
static inline int rnd(int n){ return (int)(xr()%(unsigned)n); }

static void rebuild(St *s){
    int a,b,n=0;
    for(a=0;a<N;a++){
        int pa=s->p[a];
        for(b=a+1;b<N;b++){
            if(s->cnt[b-a][s->p[b]-pa+N]>1) s->coll[n++]=a*N+b;
        }
    }
    s->ncoll=n;
}

static void load_from(St *s,const int*q){
    int i; for(i=0;i<N;i++) s->p[i]=q[i];
    memset(s->cnt,0,sizeof(s->cnt)); s->distinct=0;
    int a,b;
    for(a=0;a<N;a++) for(b=a+1;b<N;b++){
        int dx=b-a,dy=s->p[b]-s->p[a]+N;
        if(s->cnt[dx][dy]==0) s->distinct++;
        s->cnt[dx][dy]++;
    }
    rebuild(s);
}

static int best_distinct=0;
static int bestp[N];
static const char *outpath="/work/best_found.txt";
static void save_if_best(St*s){
    if(s->distinct>best_distinct){
        best_distinct=s->distinct;
        memcpy(bestp,s->p,sizeof(int)*N);
        FILE*f=fopen(outpath,"w"); int i;
        for(i=0;i<N;i++) fprintf(f,"%d ",s->p[i]);
        fprintf(f,"\n"); fclose(f);
        fprintf(stderr,"best %d\n",best_distinct); fflush(stderr);
    }
}

static inline int do_swap(St*s,int a,int b){
    static int ai[2*N],bi[2*N];
    int na=0,i;
    for(i=0;i<N;i++){
        if(i==a) continue;
        ai[na]= i<a?i:a; bi[na]= i<a?a:i; na++;
    }
    for(i=0;i<N;i++){
        if(i==b) continue;
        int lo=i<b?i:b, hi=i<b?b:i;
        if(lo==a||hi==a) continue;
        ai[na]=lo; bi[na]=hi; na++;
    }
    for(i=0;i<na;i++){
        int dx=bi[i]-ai[i],dy=s->p[bi[i]]-s->p[ai[i]]+N;
        if(--s->cnt[dx][dy]==0) s->distinct--;
    }
    int t=s->p[a]; s->p[a]=s->p[b]; s->p[b]=t;
    for(i=0;i<na;i++){
        int dx=bi[i]-ai[i],dy=s->p[bi[i]]-s->p[ai[i]]+N;
        if(s->cnt[dx][dy]++==0) s->distinct++;
    }
    return s->distinct;
}

static int tabu_until[N][N+1];
static long ITER;

int main(int argc,char**argv){
    long iters = argc>1? atol(argv[1]) : 1000000;
    long seed = argc>2? atol(argv[2]) : 1;
    int tenmin = argc>3? atoi(argv[3]) : 5;
    int tenmax = argc>4? atoi(argv[4]) : 15;
    int npos = argc>5? atoi(argv[5]) : 2;
    if(argc>6) outpath=argv[6];
    long restart_best = argc>7? atol(argv[7]) : 200000;
    rng_state=(unsigned long long)seed*2862933555777941757ULL+3037000493ULL;
    if(!rng_state) rng_state=88172645463325252ULL;

    St s; int q[N],i;
    for(i=0;i<N;i++) q[i]=i+1;
    for(i=N-1;i>0;i--){int j=rnd(i+1);int t=q[i];q[i]=q[j];q[j]=t;}
    load_from(&s,q);
    memset(tabu_until,0,sizeof(tabu_until));
    long last_improve=0;

    for(ITER=1;ITER<=iters;ITER++){
        save_if_best(&s);
        if(best_distinct>=NP) break;
        if(s.ncoll==0) break;
        /* choose positions to consider */
        int poslist[N*2]; int np=0;
        int tries=0;
        while(np<2 && tries<npos*3){
            int e=s.coll[rnd(s.ncoll)];
            int a=e/N,b=e%N;
            if(xr()&1){int t=a;a=b;b=t;}
            poslist[np++]=a; tries++;
            if(np<2) poslist[np++]=b;
        }
        if(np>npos) np=npos;
        int bestd=-1000, ba=-1, bb=-1;
        int cand_a[N*2], cand_b[N*2], cand_d[N*2*N]; int ncand=0;
        int pi,b2;
        for(pi=0;pi<np;pi++){
            int a=poslist[pi];
            for(b2=0;b2<N;b2++){
                if(b2==a) continue;
                int t1=tabu_until[a][s.p[b2]] > ITER;
                int t2=tabu_until[b2][s.p[a]] > ITER;
                if(t1||t2){ cand_a[ncand]=a; cand_b[ncand]=b2; cand_d[ncand]=-100; ncand++; continue; }
                int before=s.distinct;
                int after=do_swap(&s,a,b2);
                do_swap(&s,a,b2);
                int d=after-before;
                cand_a[ncand]=a; cand_b[ncand]=b2; cand_d[ncand]=d; ncand++;
                if(d>bestd){bestd=d;ba=a;bb=b2;}
            }
        }
        if(ba<0){
            /* all tabu: pick random candidate */
            int c=rnd(ncand); ba=cand_a[c]; bb=cand_b[c];
        }
        int prev=s.distinct;
        do_swap(&s,ba,bb);
        if(s.distinct>best_distinct) last_improve=ITER;
        int olda_after=s.p[bb]; /* value moved out of ba is now at bb */
        int oldb_after=s.p[ba];
        int ten=tenmin+rnd(tenmax-tenmin+1);
        tabu_until[ba][olda_after]=ITER+ten;
        tabu_until[bb][oldb_after]=ITER+ten;
        (void)prev;
        rebuild(&s);
        if(ITER-last_improve>restart_best){
            save_if_best(&s);
            /* restart from best with perturbation */
            if(best_distinct>0){
                int k; for(i=0;i<N;i++) q[i]=bestp[i];
                for(k=0;k<4;k++){int a=rnd(N),b=rnd(N);int t=q[a];q[a]=q[b];q[b]=t;}
            } else {
                for(i=0;i<N;i++) q[i]=i+1;
                for(i=N-1;i>0;i--){int j=rnd(i+1);int t=q[i];q[i]=q[j];q[j]=t;}
            }
            load_from(&s,q);
            memset(tabu_until,0,sizeof(tabu_until));
            last_improve=ITER;
        }
    }
    save_if_best(&s);
    printf("BEST %d\n",best_distinct);
    return 0;
}
