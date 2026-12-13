#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650
static int C[N+1][N+1];
static int x[N+1];
static int g[N+1];
static long long E;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(void){ rs ^= rs<<13; rs ^= rs>>7; rs ^= rs<<17; return rs; }
static inline int rndint(int n){ return (int)(rnd()%(unsigned long long)n); }
static inline double rndd(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }

static void buildC(void){
    memset(C,0,sizeof(C));
    for(int d=1; d<=N; d++){
        int L=N/d;
        for(int a=0;a<L;a++) for(int b=a;b<L;b++){
            int v=L-b;
            C[(a+1)*d][(b+1)*d]+=v;
            if(a!=b) C[(b+1)*d][(a+1)*d]+=v;
        }
    }
}
static long long computeE(void){
    long long e=0;
    for(int i=1;i<=N;i++){ int s=0; const int*ci=C[i]; for(int j=1;j<=N;j++) s+=ci[j]*x[j]; g[i]=s; e+=(long long)x[i]*s; }
    return e;
}
static inline long long delta1(int k){ return -4LL*(long long)x[k]*((long long)g[k]-(long long)C[k][k]*x[k]); }
static inline void applyflip(int k){ int s=-2*x[k]; E+=delta1(k); x[k]=-x[k]; const int*ck=C[k]; for(int j=1;j<=N;j++) g[j]+=ck[j]*s; }
static void descend(void){
    for(;;){ long long bd=0; int bk=-1;
        for(int k=1;k<=N;k++){ long long d=delta1(k); if(d<bd){bd=d;bk=k;} }
        if(bk<0) break; applyflip(bk); }
}

int main(int argc,char**argv){
    double satime = argc>3? atof(argv[3]) : 0.0;
    rs ^= (unsigned long long)(argc>4? strtoull(argv[4],0,10):7)*2654435761ULL + 1;
    buildC();
    FILE*f=fopen(argv[1],"r"); int i=1,c;
    while((c=fgetc(f))!=EOF && i<=N){ if(c=='+'){x[i]=1;i++;} else if(c=='-'){x[i]=-1;i++;} }
    fclose(f);
    if(i<=N){ fprintf(stderr,"short seed\n"); return 1; }
    E=computeE();
    long long E0=E;
    descend();
    clock_t t0=clock();
    int bestx[N+1]; long long bestE=E; memcpy(bestx,x,sizeof(x));
    while(satime>0 && (double)(clock()-t0)/CLOCKS_PER_SEC<satime){
        double T=8.0+15.0*rndd();
        while(T>0.7){
            for(int t=0;t<N;t++){ int k=1+rndint(N); long long d=delta1(k); if(d<=0||rndd()<exp(-(double)d/T)) applyflip(k); }
            if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(x));}
            T*=0.965;
        }
        descend();
        if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(x));}
        memcpy(x,bestx,sizeof(x)); E=computeE();
        int q=2+rndint(12); for(int t=0;t<q;t++) applyflip(1+rndint(N));
        descend();
    }
    if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(x));}
    FILE*o=fopen(argv[2],"w");
    for(int k=1;k<=N;k++) fputc(bestx[k]>0?'+':'-',o);
    fputc('\n',o); fclose(o);
    printf("%lld %lld\n",E0,bestE);
    return 0;
}
