#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650
static int K[N+1][N+1];
static int Kd[N+1];
static int X[N+1];
static long long y[N+1];
static long long E;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned int rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned int)(rs>>16); }
static inline double rndd(void){ return (rnd()&0xffffff)/16777216.0; }

static void buildK(void){
    memset(K,0,sizeof(K));
    for(int d=1;d<=N;d++){
        int n=N/d;
        for(int i=1;i<=n;i++) for(int j=1;j<=n;j++){
            int mx = i>j?i:j;
            K[d*i][d*j] += n-mx+1;
        }
    }
    for(int j=1;j<=N;j++) Kd[j]=K[j][j];
}
static void computeY(void){
    for(int i=1;i<=N;i++){
        long long s=0;
        for(int j=1;j<=N;j++) s += (long long)K[i][j]*X[j];
        y[i]=s;
    }
}
static long long energyDirect(void){
    long long e=0;
    for(int d=1;d<=N;d++){ int t=0; for(int i=d;i<=N;i+=d){ t+=X[i]; e+=(long long)t*t; } }
    return e;
}
static long long energyK(void){ long long e=0; for(int i=1;i<=N;i++) e += (long long)X[i]*y[i]; return e; }

static void flipj(int j){
    X[j]=-X[j];
    int xj=X[j];
    for(int i=1;i<=N;i++) y[i] += 2LL*xj*K[i][j];
    E = energyK();
}
/* faster: keep E incrementally */
static void flipj2(int j){
    long long delta = -4LL*X[j]*y[j] + 4LL*Kd[j];
    X[j]=-X[j];
    int xj=X[j];
    for(int i=1;i<=N;i++) y[i] += 2LL*xj*K[i][j];
    E += delta;
}

static int bestX[N+1]; static long long bestE=1LL<<62;
static void save(const char*path){
    FILE*fp=fopen(path,"w");
    for(int i=1;i<=N;i++) fputc(bestX[i]>0?'+':'-',fp);
    fputc('\n',fp); fclose(fp);
}

static long long descend(void){
    for(;;){
        long long bd=0; int bj=-1;
        for(int j=1;j<=N;j++){
            long long d = -4LL*X[j]*y[j] + 4LL*Kd[j];
            if(d<bd){ bd=d; bj=j; }
        }
        if(bj<0) break;
        flipj2(bj);
    }
    return E;
}

int main(int argc,char**argv){
    buildK();
    double tlimit = argc>1?atof(argv[1]):10.0;
    long long seed = argc>2?atoll(argv[2]):1;
    const char*startf = argc>3?argv[3]:"";
    rs ^= (unsigned long long)seed*2654435761ULL;
    for(int i=0;i<64;i++) rnd();
    clock_t t0=clock();
#define ELAPSED ((double)(clock()-t0)/CLOCKS_PER_SEC)
    int haveStart=0;
    if(startf[0]){
        FILE*fp=fopen(startf,"r");
        if(fp){ int c,j=0; while((c=fgetc(fp))!=EOF && j<N){ if(c=='+')X[++j]=1; else if(c=='-')X[++j]=-1; } fclose(fp);
                if(j==N) haveStart=1; }
    }
    if(!haveStart) for(int i=1;i<=N;i++) X[i]= (rnd()&1)?1:-1;
    computeY(); E=energyK();
    { long long dd=energyDirect(); if(dd!=E){ printf("MISMATCH K=%lld direct=%lld\n",E,dd); return 1; } }
    bestE=E; memcpy(bestX,X,sizeof(X));
    long long iters=0, impr=0;
    while(ELAPSED<tlimit){
        iters++;
        descend();
        if(E<bestE){ bestE=E; memcpy(bestX,X,sizeof(X)); save("/work/best_full.txt");
            printf("E=%lld it=%lld\n",bestE,iters); fflush(stdout); impr++; }
        /* kick from best */
        if(rnd()%4!=0){
            memcpy(X,bestX,sizeof(X));
            int k=1+rnd()%6;
            for(int z=0;z<k;z++) X[1+rnd()%N]*=-1;
        } else {
            for(int i=1;i<=N;i++) X[i]= (rnd()&1)?1:-1;
        }
        computeY(); E=energyK();
    }
    printf("done iters=%lld bestE=%lld\n",iters,bestE);
    return 0;
}
