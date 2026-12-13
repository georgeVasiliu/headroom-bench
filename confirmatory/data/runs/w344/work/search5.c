#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650
static int Kc[N+1][N+1];   /* Kc[j][i] = K(i,j) */
static int Kd[N+1];
static int X[N+1], bestX[N+1];
static long long y[N+1];
static long long E, bestE=1LL<<62;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned int rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned int)(rs>>16); }
static inline double rndd(void){ return (rnd()&0xffffff)/16777216.0; }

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
    for(int j=1;j<=N;j++){ Kd[j]=K[j][j]; for(int i=1;i<=N;i++) Kc[j][i]=K[i][j]; }
}
static void computeY(void){
    for(int i=1;i<=N;i++){ long long s=0; for(int j=1;j<=N;j++) s+=(long long)Kc[j][i]*X[j]; y[i]=s; }
    E=0; for(int i=1;i<=N;i++) E += (long long)X[i]*y[i];
}
static inline void flipj(int j){
    long long delta = -4LL*X[j]*y[j] + 4LL*Kd[j];
    int xj=-X[j]; X[j]=xj;
    const int*row=Kc[j];
    for(int i=1;i<=N;i++) y[i] += 2LL*xj*row[i];
    E += delta;
}
static long long energyDirect(void){
    long long e=0;
    for(int d=1;d<=N;d++){ int t=0; for(int i=d;i<=N;i+=d){ t+=X[i]; e+=(long long)t*t; } }
    return e;
}
static void save(void){
    FILE*fp=fopen("/work/best_full.txt","w");
    for(int i=1;i<=N;i++) fputc(bestX[i]>0?'+':'-',fp);
    fputc('\n',fp); fclose(fp);
}
static void descend(void){
    for(;;){
        long long bd=0; int bj=-1;
        for(int j=1;j<=N;j++){ long long d=-4LL*X[j]*y[j]+4LL*Kd[j]; if(d<bd){bd=d;bj=j;} }
        if(bj<0) break;
        flipj(bj);
    }
}
int main(int argc,char**argv){
    buildK();
    double tlimit = argc>1?atof(argv[1]):10.0;
    long long seed = argc>2?atoll(argv[2]):1;
    const char*startf = argc>3?argv[3]:"";
    double T0 = argc>4?atof(argv[4]):400.0;
    double cool = argc>5?atof(argv[5]):0.85;
    long long steps = argc>6?atoll(argv[6]):20000;
    rs ^= (unsigned long long)seed*2654435761ULL;
    for(int i=0;i<64;i++) rnd();
    clock_t t0=clock();
#define ELAPSED ((double)(clock()-t0)/CLOCKS_PER_SEC)
    int haveStart=0;
    if(startf[0]){
        FILE*fp=fopen(startf,"r");
        if(fp){ int c,j=0; while((c=fgetc(fp))!=EOF && j<N){ if(c=='+')X[++j]=1; else if(c=='-')X[++j]=-1; } fclose(fp); if(j==N) haveStart=1; }
    }
    if(!haveStart) for(int i=1;i<=N;i++) X[i]=(rnd()&1)?1:-1;
    computeY(); E=energyDirect(); { long long k=0; for(int i=1;i<=N;i++) k+=(long long)X[i]*y[i]; if(k!=E){printf("MISMATCH\n");return 1;} }
    bestE=E; memcpy(bestX,X,sizeof(X)); save();
    printf("init E=%lld\n",E); fflush(stdout);
    long long rounds=0;
    while(ELAPSED<tlimit){
        rounds++;
        /* start: best perturbed or random */
        if(rnd()%5==0){ for(int i=1;i<=N;i++) X[i]=(rnd()&1)?1:-1; }
        else { memcpy(X,bestX,sizeof(X)); int k=2+rnd()%10; for(int z=0;z<k;z++) X[1+rnd()%N]*=-1; }
        computeY();
        double T=T0;
        while(T>0.3 && ELAPSED<tlimit){
            for(long long s=0;s<steps;s++){
                int j=1+rnd()%N;
                long long d=-4LL*X[j]*y[j]+4LL*Kd[j];
                if(d<=0 || rndd()<exp(-(double)d/T)) flipj(j);
            }
            T*=cool;
        }
        descend();
        if(E<bestE){ bestE=E; memcpy(bestX,X,sizeof(X)); save(); printf("E=%lld round=%lld\n",bestE,rounds); fflush(stdout); }
    }
    printf("done rounds=%lld bestE=%lld\n",rounds,bestE);
    return 0;
}
