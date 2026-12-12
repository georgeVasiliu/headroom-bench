#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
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
static double tlim;
static clock_t t0;
static inline double elapsed(){ return (double)(clock()-t0)/CLOCKS_PER_SEC; }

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
}

static inline long long curE(void){
    long long e=0; for(int p=1;p<=N;p++) e += (long long)x[p]*g[p]; return e;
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
    E=curE();
    return E;
}

static int curx[N+1], curg[N+1];
static long long curEv;

static double exptab[8192];
static void initexp(void){
    for(int i=0;i<8192;i++) exptab[i]=exp(-20.0*i/8191.0);
}
static inline double fastexp(double v){ /* v = -delta/T >= 0 magnitude */
    if(v>=20.0) return 0.0;
    int i=(int)(v*(8191.0/20.0));
    return exptab[i];
}

static void consider(void){
    if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(int)*(N+1));
        printf("best %lld t=%.1f\n",bestE,elapsed()); fflush(stdout); save(); }
}

static void ils(double maxk){
    memcpy(curx,x,sizeof(int)*(N+1)); memcpy(curg,g,sizeof(int)*(N+1)); curEv=E;
    int fails=0;
    while(fails<800){
        if(elapsed()>tlim) return;
        int k=1+rndn((int)maxk);
        for(int j=0;j<k;j++) flip(1+rndn(N));
        descend();
        if(E<curEv){
            memcpy(curx,x,sizeof(int)*(N+1)); memcpy(curg,g,sizeof(int)*(N+1)); curEv=E; fails=0;
            consider();
        } else {
            memcpy(x,curx,sizeof(int)*(N+1)); memcpy(g,curg,sizeof(int)*(N+1));
            fails++;
        }
    }
}

static void sa_thresh(double T0,double alpha,int sw){
    double T=T0;
    while(T>0.5){
        if(elapsed()>tlim) return;
        for(int s=0;s<sw*N;s++){
            int p=1+rndn(N);
            long long dd=delta(p);
            if(dd<=T) flip(p);
        }
        T*=alpha;
    }
    descend(); consider();
}

static void sa_metro(double T0,double T1,int K,int sw){
    for(int it=0;it<K;it++){
        if(elapsed()>tlim) return;
        double T=T0*pow(T1/T0,(double)it/(double)K);
        for(int s=0;s<sw*N;s++){
            int p=1+rndn(N);
            long long dd=delta(p);
            if(dd<=0 || rndd()<fastexp((double)dd/T)) flip(p);
        }
    }
    descend(); consider();
}

int main(int argc,char**argv){
    long long seed = argc>1? atoll(argv[1]) : 1;
    tlim = argc>2? atof(argv[2]) : 20.0;
    const char* startfile = (argc>3 && strcmp(argv[3],"-"))? argv[3] : NULL;
    int mode = argc>4? atoi(argv[4]) : 0;
    double par = argc>5? atof(argv[5]) : 8.0;
    rs = 0x9E3779B97F4A7C15ULL ^ (unsigned long long)seed*0x2545F4914F6CDD1DULL;
    if(rs==0) rs=88172645463325252ULL;
    buildW(); initexp();
    bestE=1LL<<62;
    if(startfile){
        FILE*f=fopen(startfile,"r"); int c,p=1;
        while((c=fgetc(f))!=EOF && p<=N){ if(c=='+'){x[p]=1;p++;} else if(c=='-'){x[p]=-1;p++;} }
        fclose(f);
        if(p<=N) for(;p<=N;p++) x[p]=(rnd()&1)?1:-1;
        recompute_g(); E=curE(); bestE=E; memcpy(bestx,x,sizeof(int)*(N+1));
        printf("start %lld\n",bestE);
    }
    t0=clock();
    int restart=0;
    while(elapsed()<tlim){
        restart++;
        if(bestE<(1LL<<60) && rndn(100)<70) memcpy(x,bestx,sizeof(int)*(N+1));
        else for(int p=1;p<=N;p++) x[p]=(rnd()&1)?1:-1;
        recompute_g();
        descend(); E=curE(); consider();
        if(mode==0) ils(par);
        else if(mode==1) sa_thresh(par, 0.997, 2);
        else sa_metro(par, 1.0, 400, 2);
    }
    printf("final %lld restarts %d\n",bestE,restart);
    return 0;
}
