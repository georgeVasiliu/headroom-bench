#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <time.h>

static int N;
static int a[600];
static int C[600];
static long long E;
static long long tabu[600];
static int dcbuf[600];
static int bestdc[600];

static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int m){ return (int)(xr()%(unsigned)m); }

static void computeC(void){
    E=0;
    for(int k=1;k<N;k++){
        int s=0;
        for(int i=1;i+k<=N;i++) s+=a[i]*a[i+k];
        C[k]=s; E+=(long long)s*s;
    }
}

static inline int deltaE(int i,int *dc){
    int ai=a[i];
    int lim1=N-i, lim2=i-1;
    int dE=0;
    for(int k=1;k<N;k++){
        int d=0;
        if(k<=lim1) d+=a[i+k];
        if(k<=lim2) d+=a[i-k];
        d = -2*ai*d;
        dc[k]=d;
        dE += 2*C[k]*d + d*d;
    }
    return dE;
}

static long long bestE;
static int besta[600];

static void savebest(const char*out){
    FILE*f=fopen(out,"w");
    for(int i=1;i<=N;i++) fputc(a[i]>0?'+':'-',f);
    fputc('\n',f);
    fclose(f);
}

int main(int argc,char**argv){
    N=atoi(argv[1]);
    double tlimit=atof(argv[2]);
    long long seed=atoll(argv[3]);
    const char*out=argv[4];
    int tenureBase = argc>5?atoi(argv[5]):10;
    int tenureRange = argc>6?atoi(argv[6]):10;
    int stallLim = argc>7?atoi(argv[7]):20000;
    rs ^= (unsigned long long)seed*0x9E3779B97F4A7C15ULL + 12345;
    for(int i=0;i<10;i++) xr();

    clock_t t0=clock();
    bestE=LLONG_MAX;

    while(1){
        double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
        if(el>tlimit) break;
        for(int i=1;i<=N;i++) a[i]= rnd(2)?1:-1;
        a[1]=1;
        computeC();
        memset(tabu,0,sizeof(long long)*(N+2));
        long long iter=0;
        long long localBest=E;
        long long lastImp=0;
        while(1){
            iter++;
            int bi=-1,bd=INT_MAX;
            for(int i=1;i<=N;i++){
                int d=deltaE(i,dcbuf);
                long long ne=E+d;
                if(tabu[i]>iter && ne>=bestE) continue;
                if(d<bd){bd=d;bi=i;}
            }
            if(bi<0) break;
            // recompute dc for bi and apply
            deltaE(bi,bestdc);
            for(int k=1;k<N;k++) C[k]+=bestdc[k];
            E+=bd;
            a[bi]=-a[bi];
            tabu[bi]=iter+tenureBase+rnd(tenureRange+1);
            if(E<bestE){
                bestE=E;
                memcpy(besta,a,sizeof(int)*(N+2));
                savebest(out);
                if(bestE==0) return 0;
            }
            if(E<localBest){ localBest=E; lastImp=iter; }
            if(iter-lastImp>stallLim) break;
            if((iter&1023)==0){
                if((double)(clock()-t0)/CLOCKS_PER_SEC>tlimit) break;
            }
        }
    }
    fprintf(stderr,"bestE=%lld\n",bestE);
    return 0;
}
