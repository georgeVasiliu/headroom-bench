#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650
#define MAXN 650

static int C[N+1][N+1];
static int x[N+1];
static long long g[N+1];
static long long dl[N+1];
static long long E;
static int bestx[N+1];
static long long bestE;

static unsigned long long rngstate;
static inline unsigned long long rnd(void){
    rngstate ^= rngstate<<13; rngstate ^= rngstate>>7; rngstate ^= rngstate<<17;
    return rngstate;
}
static inline double rndd(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }

static void buildC(void){
    memset(C,0,sizeof(C));
    for(int d=1; d<=N; d++){
        int n = N/d;
        for(int a=1;a<=n;a++)
            for(int b=1;b<=n;b++){
                int m = a>b?a:b;
                C[a*d][b*d] += (n - m + 1);
            }
    }
}

static void recompute(void){
    for(int i=1;i<=N;i++){
        long long s=0;
        const int *Ci = C[i];
        for(int j=1;j<=N;j++) s += (long long)Ci[j]*x[j];
        g[i]=s;
    }
    long long e=0;
    for(int i=1;i<=N;i++) e += (long long)x[i]*g[i];
    E=e;
    for(int i=1;i<=N;i++) dl[i] = -4LL*x[i]*(g[i] - (long long)C[i][i]*x[i]);
}

static inline void flip(int i){
    E += dl[i];
    long long xi = x[i];
    for(int j=1;j<=N;j++) g[j] -= 2*xi*(long long)C[i][j];
    x[i] = -x[i];
    for(int j=1;j<=N;j++) dl[j] = -4LL*x[j]*(g[j] - (long long)C[j][j]*x[j]);
}

static void checkbest(void){
    if(E < bestE){ bestE = E; memcpy(bestx,x,sizeof(x)); }
}

static void descend(void){
    for(;;){
        int bi=-1; long long bd=0;
        for(int i=1;i<=N;i++) if(dl[i]<bd){ bd=dl[i]; bi=i; }
        if(bi<0) break;
        flip(bi);
    }
    checkbest();
}

int main(int argc,char**argv){
    unsigned long long seed = argc>1?strtoull(argv[1],0,10):12345ULL;
    double tl = argc>2?atof(argv[2]):30.0;
    const char *out = argc>3?argv[3]:"best.txt";
    const char *initf = argc>4?argv[4]:"";
    rngstate = seed*2862933555777941757ULL + 3037000493ULL;
    if(!rngstate) rngstate=88172645463325252ULL;
    for(int k=0;k<20;k++) rnd();

    buildC();

    bestE = (long long)1<<62;
    if(initf[0]){
        FILE*f=fopen(initf,"r");
        if(f){
            char buf[100000]; int n=0;
            int ch;
            while((ch=fgetc(f))!=EOF && n<N){ if(ch=='+'){x[++n]=1;} else if(ch=='-'){x[++n]=-1;} }
            fclose(f);
            if(n!=N){ fprintf(stderr,"bad init\n"); return 1; }
            recompute(); checkbest();
        }
    }
    if(bestE == (long long)1<<62){
        for(int i=1;i<=N;i++) x[i] = (rnd()&1)?1:-1;
        recompute(); checkbest();
    }

    clock_t t0 = clock();
    double elapsed = 0;
    long long iters=0;
    // iterated local search with annealing
    while(1){
        elapsed = (double)(clock()-t0)/CLOCKS_PER_SEC;
        if(elapsed > tl) break;
        // random start from best with perturbation
        memcpy(x,bestx,sizeof(x));
        recompute();
        int k = 3 + (int)(rnd()% (unsigned)(N/6));
        for(int t=0;t<k;t++){ int i=1+(int)(rnd()%N); flip(i); }
        // anneal
        double T = 8.0;
        int steps = 4000 + (int)(rnd()%4000);
        for(int s=0;s<steps;s++){
            int i = 1+(int)(rnd()%N);
            long long d = dl[i];
            if(d<=0 || rndd() < exp(-(double)d/T)){
                flip(i);
                iters++;
            }
            if((s&63)==63){ checkbest(); }
            T *= 0.9993;
            if(T<0.05) T=0.05;
        }
        descend();
        // occasionally restart fully random
        if((rnd()%40)==0){
            for(int i=1;i<=N;i++) x[i] = (rnd()&1)?1:-1;
            recompute(); descend();
        }
    }
    checkbest();
    FILE*f=fopen(out,"w");
    for(int i=1;i<=N;i++) fputc(bestx[i]==1?'+':'-',f);
    fputc('\n',f);
    fclose(f);
    printf("bestE %lld  iters %lld\n",bestE,iters);
    return 0;
}
