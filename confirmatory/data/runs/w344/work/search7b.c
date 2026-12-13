#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650
static int Krow[N+1][N+1], Kcol[N+1][N+1], Kd[N+1];
static int X[N+1], bestX[N+1];
static long long y[N+1];
static long long E, bestE=1LL<<62;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned int rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned int)(rs>>16); }

static void buildK(void){
    static int K[N+1][N+1];
    memset(K,0,sizeof(K));
    for(int d=1;d<=N;d++){
        int n=N/d;
        for(int i=1;i<=n;i++) for(int j=1;j<=n;j++){
            int mx=i>j?i:j;
            K[d*i][d*j] += n-mx+1;
        }
    }
    for(int j=1;j<=N;j++){ Kd[j]=K[j][j];
        for(int i=1;i<=N;i++){ Krow[j][i]=K[j][i]; Kcol[j][i]=K[i][j]; } }
}
static void computeY(void){
    for(int i=1;i<=N;i++){ long long s=0; for(int j=1;j<=N;j++) s+=(long long)Kcol[j][i]*X[j]; y[i]=s; }
    E=0; for(int i=1;i<=N;i++) E+=(long long)X[i]*y[i];
}
static inline void flipj(int j){
    long long delta=-4LL*X[j]*y[j]+4LL*Kd[j];
    int xj=-X[j]; X[j]=xj;
    const int*row=Kcol[j];
    for(int i=1;i<=N;i++) y[i]+=2LL*xj*row[i];
    E+=delta;
}
static long long energyDirect(void){
    long long e=0;
    for(int d=1;d<=N;d++){ int t=0; for(int i=d;i<=N;i+=d){ t+=X[i]; e+=(long long)t*t; } }
    return e;
}
static void save(const char*p){
    FILE*fp=fopen(p,"w");
    for(int i=1;i<=N;i++) fputc(bestX[i]>0?'+':'-',fp);
    fputc('\n',fp); fclose(fp);
}
static void descend1(void){
    for(;;){
        long long bd=0; int bj=-1;
        for(int j=1;j<=N;j++){ long long d=-4LL*X[j]*y[j]+4LL*Kd[j]; if(d<bd){bd=d;bj=j;} }
        if(bj<0) break;
        flipj(bj);
    }
}
static int bestPair(long long*bd){
    long long best=0; int bi=-1,bj=-1;
    for(int j=1;j<=N;j++){
        long long dj=-4LL*X[j]*y[j]+4LL*Kd[j];
        const int*row=Krow[j];
        int xj=X[j];
        for(int k=j+1;k<=N;k++){
            long long dk=-4LL*X[k]*y[k]+4LL*Kd[k];
            long long d=dj+dk+8LL*row[k]*xj*X[k];
            if(d<best){ best=d; bi=j; bj=k; }
        }
    }
    *bd=best;
    if(bi<0) return 0;
    flipj(bi); flipj(bj);
    return 1;
}
int main(int argc,char**argv){
    buildK();
    double tlimit=argc>1?atof(argv[1]):10.0;
    long long seed=argc>2?atoll(argv[2]):1;
    const char*startf=argc>3?argv[3]:"";
    rs ^= (unsigned long long)seed*2654435761ULL;
    for(int i=0;i<64;i++) rnd();
    clock_t t0=clock();
#define ELAPSED ((double)(clock()-t0)/CLOCKS_PER_SEC)
    int haveStart=0;
    if(startf[0]){ FILE*fp=fopen(startf,"r");
        if(fp){ int c,j=0; while((c=fgetc(fp))!=EOF&&j<N){ if(c=='+')X[++j]=1; else if(c=='-')X[++j]=-1; } fclose(fp); if(j==N) haveStart=1; } }
    if(!haveStart) for(int i=1;i<=N;i++) X[i]=(rnd()&1)?1:-1;
    computeY(); E=energyDirect();
    bestE=E; memcpy(bestX,X,sizeof(X)); save("/work/best_full.txt");
    printf("init E=%lld\n",E); fflush(stdout);
    long long rounds=0,pairs=0;
    while(ELAPSED<tlimit){
        rounds++;
        descend1();
        long long bd;
        while(bestPair(&bd)){ pairs++; descend1(); }
        if(E<bestE){ bestE=E; memcpy(bestX,X,sizeof(X)); save("/work/best_full.txt");
            printf("E=%lld rounds=%lld pairs=%lld\n",bestE,rounds,pairs); fflush(stdout); }
        if(rnd()%4==0){ for(int i=1;i<=N;i++) X[i]=(rnd()&1)?1:-1; }
        else { memcpy(X,bestX,sizeof(X)); int k=2+rnd()%24; for(int z=0;z<k;z++) X[1+rnd()%N]*=-1; }
        computeY();
    }
    printf("done rounds=%lld pairs=%lld bestE=%lld\n",rounds,pairs,bestE);
    return 0;
}
