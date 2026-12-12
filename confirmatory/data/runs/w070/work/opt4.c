#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <time.h>

#define N 650

static int x[N+1];
static int C[N+1][N+1];      /* C[i][j] for i<j : coefficient */
static long long dl[N+1];    /* current single-flip deltas */
static long long E;
static int M[N+1];

static uint64_t rs = 88172645463325252ULL;
static inline uint64_t xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double urand(void){ return (double)(xr()>>11) * (1.0/9007199254740992.0); }
static inline int rndn(int n){ return (int)(xr()%(uint64_t)n); }

static inline int CC(int i,int k){ return i<k? C[i][k] : C[k][i]; }

static void buildC(void){
    for(int d=1;d<=N;d++) M[d]=N/d;
    for(int d=1;d<=N;d++){
        for(int i=d;i<=N;i+=d){
            for(int j=i+d;j<=N;j+=d){
                C[i][j] += M[d]-j/d+1;
            }
        }
    }
}

/* exact energy from x */
static long long trueE(void){
    long long e=0;
    for(int d=1;d<=N;d++){
        int s=0;
        for(int i=d;i<=N;i+=d){ s+=x[i]; e+=(long long)s*s; }
    }
    return e;
}

static void initdelta(void){
    for(int i=1;i<=N;i++){
        long long F=0;
        for(int j=1;j<i;j++) F += (long long)C[j][i]*x[j];
        for(int j=i+1;j<=N;j++) F += (long long)C[i][j]*x[j];
        dl[i] = -4LL*x[i]*F;
    }
    E = trueE();
}

static inline void flip(int k){
    int xk=x[k];
    E += dl[k];
    for(int i=1;i<=N;i++) if(i!=k) dl[i] += 8LL*x[i]*CC(i,k)*xk;
    dl[k] = -dl[k];
    x[k] = -xk;
}

/* 1-flip steepest descent */
static void desc1(void){
    for(;;){
        long long best=0; int bk=-1;
        for(int k=1;k<=N;k++) if(dl[k]<best){ best=dl[k]; bk=k; }
        if(bk<0) break;
        flip(bk);
    }
}

/* best pair improvement; returns 1 if improved */
static int step2(void){
    long long best=0; int bi=-1,bj=-1;
    for(int i=1;i<N;i++){
        long long di=dl[i];
        for(int j=i+1;j<=N;j++){
            long long d2 = di+dl[j]+8LL*x[i]*x[j]*C[i][j];
            if(d2<best){ best=d2; bi=i; bj=j; }
        }
    }
    if(bi<0) return 0;
    flip(bi); flip(bj);
    return 1;
}

static void descall(int maxpair){
    desc1();
    for(int t=0;t<maxpair;t++){
        if(!step2()) break;
        desc1();
    }
}

static int bestx[N+1];
static long long bestE;

static void save_best(const char *fn, const int *xx, long long e){
    FILE *f=fopen(fn,"w");
    for(int i=1;i<=N;i++) fputc(xx[i]>0?'+':'-',f);
    fputc('\n',f);
    fclose(f);
    fprintf(stderr,"saved E=%lld score=%lld\n", e, 1000000000LL/e);
}

int main(int argc,char**argv){
    double tlimit = argc>1? atof(argv[1]) : 10.0;
    rs = argc>2? (uint64_t)strtoull(argv[2],0,10) : 12345;
    int Pmax = argc>3? atoi(argv[3]) : 6;
    int maxpair = argc>4? atoi(argv[4]) : 6;
    const char *outp = argc>5? argv[5] : "/work/best3.txt";
    const char *seedf = argc>6? argv[6] : "";
    buildC();
    clock_t t0=clock();
    bestE=1LL<<60;
    if(seedf[0]){
        FILE *f=fopen(seedf,"r");
        if(f){ char buf[8192]; size_t n=fread(buf,1,sizeof(buf)-1,f); buf[n]=0; fclose(f);
            int j=1;
            for(size_t i=0;i<n&&j<=N;i++){ if(buf[i]=='+') x[j++]=1; else if(buf[i]=='-') x[j++]=-1; }
            if(j==N+1){ initdelta(); descall(maxpair);
                if(trueE()!=E){ fprintf(stderr,"BUG E=%lld true=%lld\n",E,trueE()); return 1; }
                bestE=E; memcpy(bestx,x,sizeof(int)*(N+1)); }
            else fprintf(stderr,"seed parse failed\n");
        }
    }
    if(bestE==(1LL<<60)){
        for(int i=1;i<=N;i++) x[i]=(xr()&1)?1:-1;
        initdelta(); descall(maxpair);
        if(trueE()!=E){ fprintf(stderr,"BUG E=%lld true=%lld\n",E,trueE()); return 1; }
        bestE=E; memcpy(bestx,x,sizeof(int)*(N+1));
    }
    save_best(outp,bestx,bestE);
    fprintf(stderr,"init bestE=%lld\n",bestE);
    double thr = argc>7? atof(argv[7]) : 0.0;
    int Restart = argc>8? atoi(argv[8]) : 100000;
    long long iters=0, impr=0;
    int curx[N+1]; long long curE=bestE;
    memcpy(curx,bestx,sizeof(int)*(N+1));
    int since=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit){
        memcpy(x,curx,sizeof(int)*(N+1));
        initdelta();
        int P=1+rndn(Pmax);
        for(int p=0;p<P;p++) flip(1+rndn(N));
        descall(maxpair);
        iters++;
        if(E<bestE){
            bestE=E; memcpy(bestx,x,sizeof(int)*(N+1)); impr++;
            if(trueE()!=E){ fprintf(stderr,"BUG E=%lld true=%lld\n",E,trueE()); return 1; }
            save_best(outp,bestx,bestE);
        }
        if((double)E <= (double)curE + thr){
            curE=E; memcpy(curx,x,sizeof(int)*(N+1)); since=0;
        } else since++;
        if(since>Restart){
            memcpy(curx,bestx,sizeof(int)*(N+1)); curE=bestE; since=0;
        }
    }
    fprintf(stderr,"done iters=%lld impr=%lld bestE=%lld score=%lld time=%.2f\n",iters,impr,bestE,1000000000LL/bestE,(double)(clock()-t0)/CLOCKS_PER_SEC);
    return 0;
}
