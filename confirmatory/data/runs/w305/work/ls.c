#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 650
static int x[N+1];
static int M[N+1];
static long long S[N+1][N+1];
static long long suf[N+1][N+1];
static long long E;
static int divs[N+1][64], ndiv[N+1];

static unsigned long long rs;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rint(int n){ return (int)(rnd()%(unsigned long long)n); }

static void init_tables(void){
    for(int d=1;d<=N;d++){ M[d]=N/d; ndiv[d]=0; }
    for(int d=1;d<=N;d++) for(int p=d;p<=N;p+=d) divs[p][ndiv[p]++]=d;
}

static void build(void){
    E=0;
    for(int d=1;d<=N;d++){
        long long t=0; int m=M[d];
        for(int i=1;i<=m;i++){ t+=x[i*d]; S[d][i]=t; E+=t*t; }
        long long s=0;
        for(int i=m;i>=1;i--){ s+=S[d][i]; suf[d][i]=s; }
    }
}

static inline long long delta(int p){
    long long r=0;
    for(int k=0;k<ndiv[p];k++){
        int d=divs[p][k]; int i=p/d;
        r += -4LL*x[p]*suf[d][i] + 4LL*(M[d]-i+1);
    }
    return r;
}

static inline void flip(int p){
    int xo=x[p];
    x[p]=-xo;
    for(int k=0;k<ndiv[p];k++){
        int d=divs[p][k]; int i=p/d; int m=M[d];
        for(int j=i;j<=m;j++) S[d][j]-=2*xo;
        long long s=0;
        for(int j=m;j>=1;j--){ s+=S[d][j]; suf[d][j]=s; }
    }
    E += 0; /* caller tracks */
}

/* recompute E exactly */
static long long exactE(void){
    long long e=0;
    for(int d=1;d<=N;d++){
        long long t=0; int m=M[d];
        for(int i=1;i<=m;i++){ t+=x[i*d]; e+=t*t; }
    }
    return e;
}

/* steepest descent; returns final E */
static long long descend(void){
    for(;;){
        long long bestd=0; int bestp=-1; int cnt=0;
        for(int p=1;p<=N;p++){
            long long dd=delta(p);
            if(dd<bestd){ bestd=dd; bestp=p; cnt=1; }
            else if(dd==bestd && dd<0){ cnt++; if(rint(cnt)==0) bestp=p; }
        }
        if(bestp<0) break;
        flip(bestp);
        E+=bestd;
    }
    return E;
}

int main(int argc,char**argv){
    long long seed = argc>1? atoll(argv[1]) : 12345;
    double tlim = argc>2? atof(argv[2]) : 20.0;
    rs = 0x9E3779B97F4A7C15ULL ^ (unsigned long long)seed*0x2545F4914F6CDD1DULL;
    if(rs==0) rs=88172645463325252ULL;
    init_tables();
    clock_t t0=clock();
    long long bestE = (1LL<<62);
    int bestx[N+1];
    long long iters=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tlim){
        for(int p=1;p<=N;p++) x[p]= (rnd()&1)?1:-1;
        build();
        descend();
        /* ILS */
        int cur[N+1]; memcpy(cur,x,sizeof(int)*(N+1));
        long long curE=E;
        long long localbest=curE; int lbx[N+1]; memcpy(lbx,cur,sizeof(int)*(N+1));
        int stale=0;
        while(stale<400 && (double)(clock()-t0)/CLOCKS_PER_SEC < tlim){
            iters++;
            /* kick: flip k random positions */
            int k=1+rint(6);
            for(int j=0;j<k;j++){ int p=1+rint(N); flip(p); }
            E=exactE();
            descend();
            if(E<curE){ memcpy(cur,x,sizeof(int)*(N+1)); curE=E; stale=0; }
            else { memcpy(x,cur,sizeof(int)*(N+1)); E=curE; stale++; }
            /* restore structures consistent with x */
            if(E<curE) { }
            if(curE<localbest){ localbest=curE; memcpy(lbx,cur,sizeof(int)*(N+1)); }
            build(); /* ensure consistency */
        }
        if(localbest<bestE){
            bestE=localbest; memcpy(bestx,lbx,sizeof(int)*(N+1));
            printf("best %lld  (seed %lld iters %lld)\n", bestE, seed, iters); fflush(stdout);
            FILE*f=fopen("/work/best.txt","w");
            for(int p=1;p<=N;p++) fputc(bestx[p]==1?'+':'-',f);
            fputc('\n',f); fclose(f);
        }
    }
    printf("final best %lld iters %lld\n",bestE,iters);
    return 0;
}
