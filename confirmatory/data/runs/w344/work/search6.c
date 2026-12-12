#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

static int N;
static int *Kc;   /* Kc[j*(N+1)+i] = K(i,j) */
static int *Kd;
static int *X,*bestX;
static long long *y;
static long long E,bestE;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned int rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned int)(rs>>16); }
static inline double rndd(void){ return (rnd()&0xffffff)/16777216.0; }
static int W;

static void buildK(void){
    int *K=calloc((size_t)(N+1)*(N+1),sizeof(int));
    for(int d=1;d<=N;d++){
        int n=N/d;
        for(int i=1;i<=n;i++) for(int j=1;j<=n;j++){
            int mx=i>j?i:j;
            K[(size_t)(d*i)*(N+1)+d*j] += n-mx+1;
        }
    }
    Kc=malloc(sizeof(int)*(size_t)(N+1)*(N+1));
    Kd=malloc(sizeof(int)*(N+1));
    for(int j=1;j<=N;j++){ Kd[j]=K[(size_t)j*(N+1)+j];
        for(int i=1;i<=N;i++) Kc[(size_t)j*(N+1)+i]=K[(size_t)i*(N+1)+j]; }
    free(K);
}
static void computeY(void){
    for(int i=1;i<=N;i++){ long long s=0; for(int j=1;j<=N;j++) s+=(long long)Kc[(size_t)j*(N+1)+i]*X[j]; y[i]=s; }
    E=0; for(int i=1;i<=N;i++) E+=(long long)X[i]*y[i];
}
static inline void flipj(int j){
    long long delta=-4LL*X[j]*y[j]+4LL*Kd[j];
    int xj=-X[j]; X[j]=xj;
    const int*row=Kc+(size_t)j*(N+1);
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
static void descend(void){
    for(;;){
        long long bd=0; int bj=-1;
        for(int j=1;j<=N;j++){ long long d=-4LL*X[j]*y[j]+4LL*Kd[j]; if(d<bd){bd=d;bj=j;} }
        if(bj<0) break;
        flipj(bj);
    }
}
int main(int argc,char**argv){
    N = argc>1?atoi(argv[1]):650;
    double tlimit = argc>2?atof(argv[2]):10.0;
    long long seed = argc>3?atoll(argv[3]):1;
    const char*startf = argc>4?argv[4]:"";
    double T0 = argc>5?atof(argv[5]):400.0;
    double cool = argc>6?atof(argv[6]):0.85;
    long long steps = argc>7?atoll(argv[7]):20000;
    buildK();
    X=calloc(N+1,sizeof(int)); bestX=calloc(N+1,sizeof(int)); y=calloc(N+1,sizeof(long long));
    rs ^= (unsigned long long)seed*2654435761ULL;
    for(int i=0;i<64;i++) rnd();
    clock_t t0=clock();
#define ELAPSED ((double)(clock()-t0)/CLOCKS_PER_SEC)
    int haveStart=0;
    if(startf[0]){ FILE*fp=fopen(startf,"r");
        if(fp){ int c,j=0; while((c=fgetc(fp))!=EOF && j<N){ if(c=='+')X[++j]=1; else if(c=='-')X[++j]=-1; } fclose(fp); if(j==N) haveStart=1; } }
    if(!haveStart) for(int i=1;i<=N;i++) X[i]=(rnd()&1)?1:-1;
    computeY(); E=energyDirect();
    bestE=E; memcpy(bestX,X,sizeof(int)*(N+1));
    long long lb=0; for(int d=1;d<=N;d++) lb+=(N/d+1)/2;
    long long rounds=0;
    while(ELAPSED<tlimit){
        rounds++;
        if(rnd()%5==0){ for(int i=1;i<=N;i++) X[i]=(rnd()&1)?1:-1; }
        else { memcpy(X,bestX,sizeof(int)*(N+1)); int k=2+rnd()%10; for(int z=0;z<k;z++) X[1+rnd()%N]*=-1; }
        computeY();
        double T=T0;
        while(T>0.3 && ELAPSED<tlimit){
            for(long long s=0;s<steps;s++){
                int j=1+rnd()%N;
                long long d=-4LL*X[j]*y[j]+4LL*Kd[j];
                if(d<=0||rndd()<exp(-(double)d/T)) flipj(j);
            }
            T*=cool;
        }
        descend();
        if(E<bestE){ bestE=E; memcpy(bestX,X,sizeof(int)*(N+1)); }
    }

    printf("N=%d bestE=%lld LB=%lld ratio=%.4f  (rounds=%lld)\n",N,bestE,lb,(double)bestE/lb,rounds);
    if(argc>8) save(argv[8]);
    return 0;
}
