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
static int bestx[N+1];
static long long bestE;

static unsigned long long rs;
static inline unsigned long long rnd(void){ rs ^= rs<<13; rs ^= rs>>7; rs ^= rs<<17; return rs; }
static inline int rndint(int n){ return (int)(rnd()%(unsigned long long)n); }
static inline double rndd(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }

static void buildC(void){
    memset(C,0,sizeof(C));
    for(int d=1; d<=N; d++){
        int L=N/d;
        for(int a=1;a<=L;a++) for(int b=1;b<=L;b++){
            int m = a>b?a:b;
            C[a*d][b*d] += L-m+1;
        }
    }
}

static long long computeE(void){
    long long e=0;
    for(int i=1;i<=N;i++){ int s=0; for(int j=1;j<=N;j++) s+=C[i][j]*x[j]; g[i]=s; e += (long long)x[i]*s; }
    return e;
}

static void note(void){
    if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(int)*(N+1)); }
}

static inline long long delta_of(int k){
    return -4LL*(long long)x[k]*( (long long)g[k] - (long long)C[k][k]*x[k] );
}
static inline void doflip(int k){
    int s=-2*x[k];
    E += delta_of(k);
    x[k] = -x[k];
    for(int j=1;j<=N;j++) g[j] += C[k][j]*s;
}

static void descend(void){
    for(;;){
        long long bd=0; int bk=-1;
        for(int k=1;k<=N;k++){
            long long d=delta_of(k);
            if(d<bd){ bd=d; bk=k; }
        }
        if(bk<0) break;
        doflip(bk);
        note();
    }
}

static void writebest(const char *fn){
    FILE *f=fopen(fn,"w");
    for(int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}

static clock_t t0;
static double el(void){ return (double)(clock()-t0)/CLOCKS_PER_SEC; }

int main(int argc,char**argv){
    double tlimit = argc>1? atof(argv[1]) : 10.0;
    rs = argc>2? strtoull(argv[2],0,10) : 88172645463325252ULL;
    if(!rs) rs=1;
    buildC();
    t0=clock();
    bestE = (long long)1<<62;

    int seed[N+1];
    /* seed 1: alternating, seed 2: thue-morse */
    for(int i=1;i<=N;i++) seed[i] = (i&1)?1:-1;
    for(int i=1;i<=N;i++) x[i]=seed[i];
    E=computeE(); note(); descend();
    fprintf(stderr,"alt descent E=%lld\n",E);
    for(int i=1;i<=N;i++){ int t=0,u=i; while(u){ t^=(u&1); u>>=1; } seed[i] = t?-1:1; }
    for(int i=1;i<=N;i++) x[i]=seed[i];
    E=computeE(); note(); descend();
    fprintf(stderr,"tm descent E=%lld\n",E);

    long long iter=0;
    int cyc=0;
    while(el()<tlimit){
        cyc++;
        /* start */
        double r=rndd();
        if(bestE==((long long)1<<62) || r<0.35){
            for(int i=1;i<=N;i++) x[i] = (rnd()&1)?1:-1;
        } else {
            memcpy(x,bestx,sizeof(int)*(N+1));
            int q = 2 + rndint(10);
            E=computeE();
            for(int t=0;t<q;t++) doflip(1+rndint(N));
        }
        E=computeE(); note();
        descend();
        /* SA phase */
        double T = 10.0 + 20.0*rndd();
        while(T>0.7){
            if(el()>tlimit) break;
            for(int t=0;t<N;t++){
                int k=1+rndint(N);
                long long d = delta_of(k);
                if(d<=0 || rndd() < exp(-(double)d/T)) doflip(k);
                iter++;
            }
            if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(int)*(N+1)); writebest("/work/best.txt"); }
            T*=0.96;
        }
        descend();
        note();
        if((cyc&15)==0) fprintf(stderr,"el %.1f best %lld E %lld iter %lld\n",el(),bestE,E,iter);
    }
    writebest("/work/best.txt");
    printf("%lld\n",bestE);
    return 0;
}
