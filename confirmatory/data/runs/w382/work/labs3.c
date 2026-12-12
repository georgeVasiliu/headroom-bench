#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <limits.h>
#include <immintrin.h>

#define N 178
#define KK (N-1)          /* 177 shifts */
#define WN (5*N)

static int a[N];
static int W[WN];         /* W[2N+x] = a[x], 0 elsewhere */
static int Mr[4*N];       /* Mr[j] = W[4N-j]  ->  Mr[2N-i+k] = a[i-k] */
static int C[N];
static long long E;
static int tabu[N];
static unsigned long long rs;

static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int m){ return (int)(xr()%(unsigned)m); }

static void syncall(void){
    memset(W,0,sizeof(W));
    memset(Mr,0,sizeof(Mr));
    for(int i=0;i<N;i++){ W[2*N+i]=a[i]; Mr[2*N-i]=a[i]; }
}

static long long computeE(void){
    long long e=0;
    for(int k=1;k<N;k++){ int c=0; for(int i=0;i<N-k;i++) c+=a[i]*a[i+k]; C[k]=c; e+=(long long)c*c; }
    return e;
}

static inline long long flipdelta(int i){
    const int *pk = W + 2*N + i;
    const int *mk = Mr + (2*N - i);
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
    {
        int tmp[8]; _mm256_storeu_si256((__m256i*)tmp,vs1);
        for(int j=0;j<8;j++) s1+=tmp[j];
        _mm256_storeu_si256((__m256i*)tmp,vs2);
        for(int j=0;j<8;j++) s2+=tmp[j];
    }
    for(;k<N;k++){ int t=pk[k]+mk[k]; s1+=C[k]*t; s2+=t*t; }
    return -4LL*W[2*N+i]*s1 + 4LL*s2;
}

static inline void doflip(int i,long long d){
    const int *pk = W + 2*N + i;
    const int *mk = Mr + (2*N - i);
    int ai=W[2*N+i];
    for(int k=1;k<N;k++){ int t=pk[k]+mk[k]; C[k]-=2*ai*t; }
    a[i]=-ai; W[2*N+i]=-ai; Mr[2*N-i]=-ai;
    E+=d;
}

static long long bestE;
static int besta[N];

static void savebest(const char *path){
    FILE *f=fopen(path,"w");
    if(!f) return;
    for(int i=0;i<N;i++) fputc(besta[i]>0?'+':'-',f);
    fputc('\n',f);
    fclose(f);
}

static const char *outpath="/work/solution.txt";
static void setbest(long long e){
    bestE=e;
    memcpy(besta,a,sizeof(a));
    savebest(outpath);
    fprintf(stderr,"best E=%lld score=%lld\n",e,(long long)(15842000000LL/e));
    fflush(stderr);
}

static void randominit(void){
    for(int i=0;i<N;i++) a[i]=(xr()&1)?1:-1;
    syncall(); E=computeE();
}

static double cpu_now(void){ return (double)clock()/CLOCKS_PER_SEC; }

int main(int argc,char**argv){
    unsigned long long seed = argc>1?strtoull(argv[1],0,10):12345;
    double timelimit = argc>2?atof(argv[2]):10.0;
    long long stagnation = argc>3?atoll(argv[3]):150000;
    int tenurelo = argc>4?atoi(argv[4]):10;
    int tenurehi = argc>5?atoi(argv[5]):20;
    if(argc>6) outpath=argv[6];
    rs = seed*6364136223846793005ULL + 1442695040888963407ULL;
    if(!rs) rs=88172645463325252ULL;
    for(int i=0;i<100;i++) xr();

    bestE=LLONG_MAX;
    FILE *f=fopen(argc>7?argv[7]:"/work/seed.txt","r");
    if(f){
        char buf[4096]; int n=0,c;
        while((c=fgetc(f))!=EOF && n<4096){ if(c=='+') buf[n++]=1; else if(c=='-') buf[n++]=-1; }
        fclose(f);
        if(n==N){ memcpy(a,buf,sizeof(a)); syncall(); E=computeE(); setbest(E); }
    }
    if(bestE==LLONG_MAX){ randominit(); setbest(E); }

    long long iter=0,lastimprove=0, stepsbest=0;
    int restarts=0;
    double t0=cpu_now(), tstart=t0;
    while(1){
        if((iter&1023)==0 && cpu_now()-tstart>timelimit) break;
        iter++;
        int off=rnd(N);
        int bi=-1; long long bd=LLONG_MAX;
        for(int j=0;j<N;j++){
            int i=off+j; if(i>=N) i-=N;
            long long d=flipdelta(i);
            if(tabu[i]>=iter && !(E+d<bestE)) continue;
            if(d<bd){ bd=d; bi=i; }
        }
        if(bi<0){ bi=rnd(N); bd=flipdelta(bi); }
        doflip(bi,bd);
        tabu[bi]=iter+tenurelo+rnd(tenurehi-tenurelo+1);
        if(E<bestE){ setbest(E); lastimprove=iter; stepsbest=iter; }
        if(iter-lastimprove>stagnation){
            restarts++;
            randominit();
            lastimprove=iter;
            memset(tabu,0,sizeof(tabu));
        }
    }
    double dt=cpu_now()-t0;
    fprintf(stderr,"done best=%lld restarts=%d steps=%lld rate=%.0f/s\n",bestE,restarts,iter,iter/dt);
    return 0;
}
