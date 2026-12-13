#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 178
#define OFF N
static int a[N];
static int aa[3*N+2];
static int C[N];
static long long E;
static unsigned long long rngstate;

static inline unsigned long long rnd64(void){
    rngstate ^= rngstate << 13; rngstate ^= rngstate >> 7; rngstate ^= rngstate << 17;
    return rngstate;
}
static inline int rndint(int m){ return (int)(rnd64() % (unsigned long long)m); }

static void set_a(int i,int v){ a[i]=v; aa[OFF+i]=v; }

static long long computeE(void){
    long long e=0;
    for(int k=1;k<N;k++){
        int c=0;
        for(int i=0;i+k<N;i++) c+=a[i]*a[i+k];
        C[k]=c; e+=(long long)c*c;
    }
    return e;
}

static inline int deltaE(int i){
    const int ai=a[i];
    const int *p=aa+OFF+i;
    int de=0;
    for(int k=1;k<N;k++){
        int s=p[-k]+p[k];
        int d=-2*ai*s;
        int c=C[k];
        de+=2*c*d+d*d;
    }
    return de;
}

static void doflip(int i){
    const int ai=a[i];
    const int *p=aa+OFF+i;
    for(int k=1;k<N;k++){
        int s=p[-k]+p[k];
        int d=-2*ai*s;
        E += 2*(long long)C[k]*d + (long long)d*d;
        C[k]+=d;
    }
    set_a(i,-ai);
}

static int bestseq[N];
static long long bestE;
static double tlimit;
static int tenureBase;
static int tenureRand;

static double now(void){
    struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts);
    return ts.tv_sec + 1e-9*ts.tv_nsec;
}

static void savebest(void){
    FILE *f=fopen("best.txt","w");
    for(int i=0;i<N;i++) fputc(bestseq[i]>0?'+':'-',f);
    fputc('\n',f);
    fclose(f);
}

int main(int argc,char**argv){
    rngstate = argc>1 ? strtoull(argv[1],0,10) : 88172645463325252ULL;
    tlimit = argc>2 ? atof(argv[2]) : 5.0;
    tenureBase = argc>3 ? atoi(argv[3]) : 10;
    tenureRand = argc>4 ? atoi(argv[4]) : 5;
    if(rngstate==0) rngstate=12345;
    bestE = 1LL<<60;
    double t0=now();
    long long totalIter=0, restarts=0;
    int tabu[N];
    while(now()-t0 < tlimit){
        for(int i=0;i<N;i++) set_a(i, (rnd64()&1)?1:-1);
        aa[0]=0; aa[3*N]=0; aa[3*N+1]=0;
        E=computeE();
        restarts++;
        for(int i=0;i<N;i++) tabu[i]=-1;
        long long iter=0;
        long long lastImp=0;
        int noImpLimit = 20000;
        while(now()-t0 < tlimit){
            iter++; totalIter++;
            int bi=-1; int bde=0x7fffffff;
            for(int i=0;i<N;i++){
                int de=deltaE(i);
                if(iter < tabu[i]){
                    if(E+de >= bestE) continue; /* aspiration */
                }
                if(de<bde){ bde=de; bi=i; }
            }
            if(bi<0) break;
            doflip(bi);
            tabu[bi]=iter + tenureBase + rndint(tenureRand+1);
            if(E<bestE){
                bestE=E; memcpy(bestseq,a,sizeof(a)); lastImp=iter; savebest();
                fprintf(stderr,"E=%lld iter=%lld restarts=%lld\n",bestE,iter,restarts);
            }
            if(iter-lastImp > noImpLimit) break;
        }
    }
    fprintf(stderr,"bestE=%lld restarts=%lld iters=%lld\n",bestE,restarts,totalIter);
    printf("%lld\n",bestE);
    return 0;
}
