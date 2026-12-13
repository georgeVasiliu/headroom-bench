#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 650
static int x[N+1];
static int M[N+1];
static int W[N+1][N+1];
static int g[N+1];
static long long E;

static unsigned long long rs;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndn(int n){ return (int)(rnd()%(unsigned long long)n); }
static inline double rndd(){ return (double)(rnd()>>11)*(1.0/9007199254740992.0); }

static long long bestE;
static int bestx[N+1];

static void save(void){
    FILE*f=fopen("/work/best.txt","w");
    for(int p=1;p<=N;p++) fputc(bestx[p]==1?'+':'-',f);
    fputc('\n',f); fclose(f);
}

static void buildW(void){
    memset(W,0,sizeof(W));
    for(int d=1;d<=N;d++){
        int m=N/d; M[d]=m;
        for(int i=1;i<=m;i++){
            int *row=W[i*d];
            for(int j=1;j<=m;j++) row[j*d] += m - (i>j?i:j) + 1;
        }
    }
}

static void recompute_g(void){
    for(int p=1;p<=N;p++){
        int s=0; int *row=W[p];
        for(int q=1;q<=N;q++) s+=row[q]*x[q];
        g[p]=s;
    }
    E=0; for(int p=1;p<=N;p++) E += (long long)x[p]*g[p];
}

static inline long long exactE(void){
    long long e=0;
    for(int d=1;d<=N;d++){
        long long t=0; int m=M[d];
        for(int i=1;i<=m;i++){ t+=x[i*d]; e+=t*t; }
    }
    return e;
}

static inline void flip(int p){
    int xo=x[p];
    x[p]=-xo;
    int *row=W[p];
    int c=-2*xo;
    for(int q=1;q<=N;q++) g[q]+=c*row[q];
}

static inline long long delta(int p){ return -2LL*x[p]*g[p] + 2LL*W[p][p]; }

static long long descend(void){
    for(;;){
        long long bd=0; int bp=-1,cnt=0;
        for(int p=1;p<=N;p++){
            long long dd=delta(p);
            if(dd<bd){ bd=dd; bp=p; cnt=1; }
            else if(dd==bd && dd<0){ cnt++; if(rndn(cnt)==0) bp=p; }
        }
        if(bp<0) break;
        flip(bp);
    }
    E=exactE();
    return E;
}

int main(int argc,char**argv){
    long long seed = argc>1? atoll(argv[1]) : 1;
    double tlim = argc>2? atof(argv[2]) : 20.0;
    const char* startfile = argc>3 && strcmp(argv[3],"-")? argv[3] : NULL;
    double T0 = argc>4? atof(argv[4]) : 30.0;
    rs = 0x9E3779B97F4A7C15ULL ^ (unsigned long long)seed*0x2545F4914F6CDD1DULL;
    if(rs==0) rs=88172645463325252ULL;
    buildW();
    bestE=1LL<<62;
    if(startfile){
        FILE*f=fopen(startfile,"r"); int c,p=1;
        while((c=fgetc(f))!=EOF && p<=N){ if(c=='+'){x[p]=1;p++;} else if(c=='-'){x[p]=-1;p++;} }
        fclose(f);
        if(p<=N) for(;p<=N;p++) x[p]=(rnd()&1)?1:-1;
        recompute_g(); bestE=exactE(); memcpy(bestx,x,sizeof(int)*(N+1));
        printf("start %lld\n",bestE);
    }
    clock_t t0=clock();
    long long acc=0,att=0;
    int restart=0;
    while(1){
        double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
        if(el>tlim) break;
        restart++;
        if(bestE<(1LL<<60) && rndn(100)<60) memcpy(x,bestx,sizeof(int)*(N+1));
        else for(int p=1;p<=N;p++) x[p]=(rnd()&1)?1:-1;
        recompute_g();
        /* threshold accepting */
        double T=T0;
        while(T>0.9){
            double el2=(double)(clock()-t0)/CLOCKS_PER_SEC;
            if(el2>tlim) break;
            int sw = 3*N;
            for(int s=0;s<sw;s++){
                int p=1+rndn(N);
                long long dd=delta(p);
                att++;
                if(dd<=T || rndd() < 0.0){ flip(p); acc++; }
            }
            T*=0.995;
        }
        descend();
        if(E<bestE){
            bestE=E; memcpy(bestx,x,sizeof(int)*(N+1));
            printf("best %lld restarts %d\n",bestE,restart); fflush(stdout); save();
        }
    }
    printf("final %lld restarts %d att %lld acc %lld\n",bestE,restart,att,acc);
    return 0;
}
