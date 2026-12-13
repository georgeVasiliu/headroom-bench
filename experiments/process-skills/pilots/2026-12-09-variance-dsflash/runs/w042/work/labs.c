#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>

#define N 178

static int a[N];
static int C[N];   /* C[k], k=1..N-1 */
static int besta[N];
static long long bestE;
static double T0=1500.0, Tmin=0.05, alpha=0.995;

static inline long long energy(void){
    long long e=0;
    for(int k=1;k<N;k++) e += (long long)C[k]*C[k];
    return e;
}
static inline void recompute(void){
    for(int k=1;k<N;k++){
        int c=0;
        for(int i=0;i+k<N;i++) c += a[i]*a[i+k];
        C[k]=c;
    }
}
static inline long long deltaflip(int j){
    int aj=a[j];
    long long d=0;
    int m = j < N-1-j ? j : N-1-j;
    for(int k=1;k<=m;k++){
        int dk = aj*(a[j+k]+a[j-k]);
        d += -4*(long long)C[k]*dk + 4*(long long)dk*dk;
    }
    for(int k=m+1;k<N;k++){
        int s = (j+k<N)?a[j+k]:((j-k>=0)?a[j-k]:0);
        if(s==0) continue;
        int dk = aj*s;
        d += -4*(long long)C[k]*dk + 4*(long long)dk*dk;
    }
    return d;
}
static inline void doflip(int j){
    int aj=a[j];
    int m = j < N-1-j ? j : N-1-j;
    for(int k=1;k<=m;k++) C[k] -= 2*aj*(a[j+k]+a[j-k]);
    for(int k=m+1;k<N;k++){
        int s = (j+k<N)?a[j+k]:((j-k>=0)?a[j-k]:0);
        if(s) C[k] -= 2*aj*s;
    }
    a[j]=-aj;
}

static unsigned long long rs;
static inline unsigned long long rnd(void){
    rs ^= rs<<13; rs ^= rs>>7; rs ^= rs<<17; return rs;
}
static inline double rnd01(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }

int main(int argc,char**argv){
    double tlim = argc>1?atof(argv[1]):10.0;
    rs = argc>2?(unsigned long long)atoll(argv[2]):88172645463325252ULL;
    if(!rs) rs=12345;
    if(argc>3) T0=atof(argv[3]);
    if(argc>4) alpha=atof(argv[4]);
    const char*out = argc>5?argv[5]:"best.txt";
    bestE = 1LL<<60;
    struct timespec ts0,ts; clock_gettime(CLOCK_MONOTONIC,&ts0);
    long long iters=0, restarts=0;
    while(1){
        clock_gettime(CLOCK_MONOTONIC,&ts);
        double el = (ts.tv_sec-ts0.tv_sec)+(ts.tv_nsec-ts0.tv_nsec)*1e-9;
        if(el>tlim) break;
        /* random init */
        for(int i=0;i<N;i++) a[i] = (rnd()&1)?1:-1;
        recompute();
        long long E = energy();
        double T=T0;
        while(T>Tmin){
            int inner = 2*N;
            for(int it=0;it<inner;it++){
                int j = (int)(rnd()%(unsigned)N);
                long long d = deltaflip(j);
                if(d<=0 || rnd01() < exp(-(double)d/T)){
                    doflip(j);
                    E += d;
                    if(E<bestE){
                        bestE=E; memcpy(besta,a,sizeof(a));
                        FILE*f=fopen(out,"w");
                        for(int i=0;i<N;i++) fputc(a[i]>0?'+':'-',f);
                        fputc('\n',f); fclose(f);
                    }
                }
                iters++;
            }
            T*=alpha;
        }
        restarts++;
    }
    fprintf(stderr,"bestE=%lld restarts=%lld iters=%lld\n",bestE,restarts,iters);
    return 0;
}
