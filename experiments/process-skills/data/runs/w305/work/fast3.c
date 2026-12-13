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
    int xo=x[p]; x[p]=-xo;
    int *row=W[p]; int c=-2*xo;
    for(int q=1;q<=N;q++) g[q]+=c*row[q];
}
static inline long long delta(int p){ return -2LL*x[p]*g[p] + 2LL*W[p][p]; }

static void descend1(void){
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
}
/* 2-opt: try pairs; return improvement found */
static int twoopt_once(void){
    long long bd=0; int bp=-1,bq=-1;
    for(int p=1;p<N;p++){
        long long dp=delta(p);
        int xp=x[p]; int *row=W[p];
        for(int q=p+1;q<=N;q++){
            long long dd=dp+delta(q)+4LL*xp*x[q]*row[q];
            if(dd<bd){ bd=dd; bp=p; bq=q; }
        }
    }
    if(bp<0) return 0;
    flip(bp); flip(bq);
    descend1();
    return 1;
}
static void polish(void){
    descend1();
    int cnt=0;
    while(twoopt_once()){ cnt++; if(cnt>200) break; if(elapsed()>tlim) break; }
    E=curE();
}

static int curx[N+1], curg[N+1];
static long long curEv;

static void consider(void){
    if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(int)*(N+1));
        printf("best %lld t=%.1f\n",bestE,elapsed()); fflush(stdout); save(); }
}

/* greedy construction */
static void greedy_init(void){
    static int T[N+1];
    for(int p=0;p<=N;p++) T[p]=0;
    for(int n=1;n<=N;n++){
        int s=0;
        for(int d=1;d*d<=n;d++) if(n%d==0){ s+=T[d]; if(d*d!=n) s+=T[n/d]; }
        int xn;
        if(s>0) xn=-1; else if(s<0) xn=1; else xn=(rnd()&1)?1:-1;
        x[n]=xn;
        for(int d=1;d*d<=n;d++) if(n%d==0){ T[d]+=xn; if(d*d!=n) T[n/d]+=xn; }
    }
}

int main(int argc,char**argv){
    long long seed = argc>1? atoll(argv[1]) : 1;
    tlim = argc>2? atof(argv[2]) : 20.0;
    const char* startfile = (argc>3 && strcmp(argv[3],"-"))? argv[3] : NULL;
    double maxk = argc>4? atof(argv[4]) : 8.0;
    rs = 0x9E3779B97F4A7C15ULL ^ (unsigned long long)seed*0x2545F4914F6CDD1DULL;
    if(rs==0) rs=88172645463325252ULL;
    buildW();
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
        int r=rndn(100);
        if(bestE<(1LL<<60) && r<45) memcpy(x,bestx,sizeof(int)*(N+1));
        else if(r<80) greedy_init();
        else for(int p=1;p<=N;p++) x[p]=(rnd()&1)?1:-1;
        recompute_g();
        polish(); consider();
        memcpy(curx,x,sizeof(int)*(N+1)); memcpy(curg,g,sizeof(int)*(N+1)); curEv=E;
        int fails=0;
        while(fails<400){
            if(elapsed()>tlim) break;
            int k=1+rndn((int)maxk);
            for(int j=0;j<k;j++) flip(1+rndn(N));
            polish();
            if(E<curEv){
                memcpy(curx,x,sizeof(int)*(N+1)); memcpy(curg,g,sizeof(int)*(N+1)); curEv=E; fails=0;
                consider();
            } else {
                memcpy(x,curx,sizeof(int)*(N+1)); memcpy(g,curg,sizeof(int)*(N+1));
                fails++;
            }
        }
    }
    printf("final %lld restarts %d\n",bestE,restart);
    return 0;
}
