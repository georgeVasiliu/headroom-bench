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

static void tabu_run(double deadline, long long *iters){
    static long long tabu[N+1];
    for(int p=1;p<=N;p++) tabu[p]=0;
    long long curE=E, bestLocal=E; int bl[N+1]; memcpy(bl,x,sizeof(int)*(N+1));
    long long it=0;
    int tmin=4+rndn(6), tmax=tmin+8+rndn(10);
    while(1){
        if((it&1023)==0){
            if((double)(clock())/CLOCKS_PER_SEC > deadline) break;
        }
        it++;
        long long bd=1LL<<62; int bp=-1; int cnt=0;
        for(int p=1;p<=N;p++){
            long long dd=delta(p);
            int isTabu = (tabu[p]>it);
            long long ne=curE+dd;
            if(isTabu && ne>=bestLocal) continue;
            if(dd<bd){ bd=dd; bp=p; cnt=1; }
            else if(dd==bd){ cnt++; if(rndn(cnt)==0) bp=p; }
        }
        if(bp<0) break;
        flip(bp);
        curE+=bd;
        tabu[bp]=it+tmin+rndn(tmax-tmin+1);
        if(curE<bestLocal){
            bestLocal=curE; memcpy(bl,x,sizeof(int)*(N+1));
            if(bestLocal<bestE){
                bestE=bestLocal; memcpy(bestx,bl,sizeof(int)*(N+1));
                printf("best %lld it=%lld\n",bestE,it); fflush(stdout);
                save();
            }
        }
        if(it>2000000) break;
    }
    *iters += it;
}

int main(int argc,char**argv){
    long long seed = argc>1? atoll(argv[1]) : 1;
    double tlim = argc>2? atof(argv[2]) : 20.0;
    rs = 0x9E3779B97F4A7C15ULL ^ (unsigned long long)seed*0x2545F4914F6CDD1DULL;
    if(rs==0) rs=88172645463325252ULL;
    init_tables();
    bestE=1LL<<62;
    clock_t t0=clock();
    double deadline = tlim;
    long long iters=0;
    int restart=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < deadline){
        restart++;
        if(restart==1 && argc>3){
            FILE*f=fopen(argv[3],"r");
            int c,p=1;
            while((c=fgetc(f))!=EOF && p<=N){ if(c=='+'){x[p]=1;p++;} else if(c=='-'){x[p]=-1;p++;} }
            fclose(f);
            if(p<=N) for(;p<=N;p++) x[p]=(rnd()&1)?1:-1;
        } else {
            for(int p=1;p<=N;p++) x[p]=(rnd()&1)?1:-1;
        }
        build();
        tabu_run(deadline,&iters);
    }
    printf("final %lld iters %lld restarts %d\n",bestE,iters,restart);
    return 0;
}
