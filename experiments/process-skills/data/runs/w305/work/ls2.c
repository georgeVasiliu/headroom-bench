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
static inline int rndn(int n){ return (int)(rnd()%(unsigned long long)n); }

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
}

static long long bestE;
static int bestx[N+1];

static void save(void){
    FILE*f=fopen("/work/best.txt","w");
    for(int p=1;p<=N;p++) fputc(bestx[p]==1?'+':'-',f);
    fputc('\n',f); fclose(f);
}

/* steepest descent; requires S,suf,E consistent with x */
static long long descend(void){
    for(;;){
        long long bd=0; int bp=-1,cnt=0;
        for(int p=1;p<=N;p++){
            long long dd=delta(p);
            if(dd<bd){ bd=dd; bp=p; cnt=1; }
            else if(dd==bd && dd<0){ cnt++; if(rndn(cnt)==0) bp=p; }
        }
        if(bp<0) break;
        flip(bp); E+=bd;
    }
    return E;
}

static int curx[N+1];
static long long curE;

int main(int argc,char**argv){
    long long seed = argc>1? atoll(argv[1]) : 1;
    double tlim = argc>2? atof(argv[2]) : 20.0;
    const char* startfile = argc>3? argv[3] : NULL;
    rs = 0x9E3779B97F4A7C15ULL ^ (unsigned long long)seed*0x2545F4914F6CDD1DULL;
    if(rs==0) rs=88172645463325252ULL;
    init_tables();
    bestE=1LL<<62;
    if(startfile){
        FILE*f=fopen(startfile,"r"); int c,p=1;
        while((c=fgetc(f))!=EOF && p<=N){ if(c=='+'){x[p]=1;p++;} else if(c=='-'){x[p]=-1;p++;} }
        fclose(f);
        if(p<=N) for(;p<=N;p++) x[p]=(rnd()&1)?1:-1;
        build(); bestE=E; memcpy(bestx,x,sizeof(int)*(N+1));
        printf("start %lld\n",bestE);
    }
    clock_t t0=clock();
    long long iters=0;
    int maxk = 12;
    while(1){
        double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
        if(el>tlim) break;
        /* init */
        if(bestE < (1LL<<60) && rndn(100)<85){
            memcpy(x,bestx,sizeof(int)*(N+1));
        } else {
            for(int p=1;p<=N;p++) x[p]=(rnd()&1)?1:-1;
        }
        build();
        descend();
        memcpy(curx,x,sizeof(int)*(N+1)); curE=E;
        int fails=0;
        while(fails<600){
            double el2=(double)(clock()-t0)/CLOCKS_PER_SEC;
            if(el2>tlim) break;
            iters++;
            int k=1+rndn(maxk);
            for(int j=0;j<k;j++){ int p=1+rndn(N); flip(p); }
            E=0; /* force rebuild of E via exact recompute in descend? no */
            /* recompute E exactly */
            { long long e=0;
              for(int d=1;d<=N;d++){ long long t=0; int m=M[d]; for(int i=1;i<=m;i++){t+=x[i*d]; e+=t*t;} }
              E=e; }
            descend();
            if(E<curE){
                memcpy(curx,x,sizeof(int)*(N+1)); curE=E; fails=0;
                if(curE<bestE){
                    bestE=curE; memcpy(bestx,curx,sizeof(int)*(N+1));
                    printf("best %lld it=%lld\n",bestE,iters); fflush(stdout); save();
                }
            } else {
                if(E==curE && rndn(2)==0){ memcpy(curx,x,sizeof(int)*(N+1)); }
                else { memcpy(x,curx,sizeof(int)*(N+1)); build(); }
                fails++;
                if(fails%100==0 && bestE<(1LL<<60)){
                    /* occasional refresh from best with big kick */
                    memcpy(x,bestx,sizeof(int)*(N+1)); build();
                    int kk=8+rndn(30);
                    for(int j=0;j<kk;j++) flip(1+rndn(N));
                    descend();
                    memcpy(curx,x,sizeof(int)*(N+1)); curE=E;
                }
            }
        }
    }
    printf("final %lld iters %lld\n",bestE,iters);
    return 0;
}
