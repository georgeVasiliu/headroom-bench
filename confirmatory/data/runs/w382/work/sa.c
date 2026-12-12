#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <limits.h>
#include <math.h>
#include <immintrin.h>

#ifndef N
#define N 178
#endif
#define WN (5*N)

static int a[N];
static int W[WN];
static int Mr[4*N];
static int C[N];
static long long E;
static unsigned long long rs;
static const char *outpath="/work/solution.txt";

static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double urand(void){ return (xr()>>11)*(1.0/9007199254740992.0); }
static inline int rnd(int m){ return (int)(xr()%(unsigned)m); }

static void syncall(void){
    memset(W,0,sizeof(W)); memset(Mr,0,sizeof(Mr));
    for(int i=0;i<N;i++){ W[2*N+i]=a[i]; Mr[2*N-i]=a[i]; }
}
static long long computeE(void){
    long long e=0;
    for(int k=1;k<N;k++){ int c=0; for(int i=0;i<N-k;i++) c+=a[i]*a[i+k]; C[k]=c; e+=(long long)c*c; }
    return e;
}
static inline long long flipdelta(int i){
    const int *pk=W+2*N+i; const int *mk=Mr+(2*N-i);
    __m256i vs1=_mm256_setzero_si256(), vs2=_mm256_setzero_si256();
    int k=1;
    for(;k+8<=N;k+=8){
        __m256i t=_mm256_add_epi32(_mm256_loadu_si256((const __m256i*)(pk+k)),
                                   _mm256_loadu_si256((const __m256i*)(mk+k)));
        __m256i c=_mm256_loadu_si256((const __m256i*)(C+k));
        vs1=_mm256_add_epi32(vs1,_mm256_mullo_epi32(c,t));
        vs2=_mm256_add_epi32(vs2,_mm256_mullo_epi32(t,t));
    }
    int s1=0,s2=0;
    { int tmp[8]; _mm256_storeu_si256((__m256i*)tmp,vs1); for(int j=0;j<8;j++) s1+=tmp[j];
      _mm256_storeu_si256((__m256i*)tmp,vs2); for(int j=0;j<8;j++) s2+=tmp[j]; }
    for(;k<N;k++){ int t=pk[k]+mk[k]; s1+=C[k]*t; s2+=t*t; }
    return -4LL*W[2*N+i]*s1+4LL*s2;
}
static inline void doflip(int i,long long d){
    const int *pk=W+2*N+i; const int *mk=Mr+(2*N-i); int ai=W[2*N+i];
    for(int k=1;k<N;k++){ int t=pk[k]+mk[k]; C[k]-=2*ai*t; }
    a[i]=-ai; W[2*N+i]=-ai; Mr[2*N-i]=-ai; E+=d;
}
static long long bestE; static int besta[N];
static void savebest(const char *p){
    FILE *f=fopen(p,"w"); if(!f) return;
    for(int i=0;i<N;i++) fputc(besta[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}
static void setbest(long long e){ bestE=e; memcpy(besta,a,sizeof(a)); savebest(outpath); }
static void randominit(void){ for(int i=0;i<N;i++) a[i]=(xr()&1)?1:-1; syncall(); E=computeE(); }
static double cpu_now(void){ return (double)clock()/CLOCKS_PER_SEC; }

int main(int argc,char**argv){
    unsigned long long seed = argc>1?strtoull(argv[1],0,10):1;
    double timelimit = argc>2?atof(argv[2]):5.0;
    double T0 = argc>3?atof(argv[3]):2.0;
    double Tf = argc>4?atof(argv[4]):0.08;
    double stepsper = argc>5?atof(argv[5]):2e7;
    if(argc>6) outpath=argv[6];
    rs = seed*6364136223846793005ULL+1442695040888963407ULL; if(!rs) rs=88172645463325252ULL;
    for(int i=0;i<100;i++) xr();
    bestE=LLONG_MAX;
    double t0=cpu_now();
    double logr = log(Tf/T0)/stepsper;
    double T=T0;
    int tab[4096];
    double lastT=-1;
    long long acc=0,prop=0;
    randominit();
    if(E<bestE) setbest(E);
    long long nexttab=0;
    for(;;){
        prop++;
        if((prop&65535)==0){
            if(cpu_now()-t0>timelimit) break;
            T*=exp(logr*65536.0);
            if(T<Tf){ T=T0; randominit(); }
        }
        if(T!=lastT){
            lastT=T;
            for(int d=0;d<4096;d++){
                double v=exp(-(double)d/T);
                tab[d]=(int)(v*2147483647.0);
                if(tab[d]==0 && d<4096){ for(int q=d;q<4096;q++) tab[q]=0; break; }
            }
        }
        int i=rnd(N);
        long long d=flipdelta(i);
        if(d<=0){ doflip(i,d); acc++; }
        else if(d<4096 && (int)(xr()>>33) < tab[d]){ doflip(i,d); acc++; }
        if(E<bestE) setbest(E);
    }
    double dt=cpu_now()-t0;
    fprintf(stderr,"SA best=%lld props=%lld acc=%lld rate=%.0f/s\n",bestE,prop,acc,prop/dt);
    return 0;
}
