#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 178

static int b[3*N+8];
static int C[N];
static int d[N];
static int best_a[N+1];
static long long bestE = (1LL<<60);
static unsigned long long rs;

static inline unsigned int xr(void){
    rs^=rs<<13; rs^=rs>>7; rs^=rs<<17;
    return (unsigned int)(rs>>32);
}
static inline double ur(void){ return (xr()>>8)*(1.0/16777216.0); }

static long long energy(void){
    long long e=0;
    for(int k=1;k<N;k++) e += (long long)C[k]*C[k];
    return e;
}
static void computeC(void){
    for(int k=1;k<N;k++){
        int c=0;
        for(int i=1;i+k<=N;i++) c += b[N+i]*b[N+i+k];
        C[k]=c;
    }
}
static void saveBest(void){
    FILE*f=fopen("/work/best.txt","w");
    if(!f) return;
    for(int i=1;i<=N;i++) fputc(b[N+i]>0?'+':'-',f);
    fputc('\n',f);
    fclose(f);
}
static void recordIfBest(void){
    long long e=energy();
    if(e<bestE){
        bestE=e;
        for(int i=1;i<=N;i++) best_a[i]=b[N+i];
        saveBest();
        fprintf(stderr,"best E=%lld score=%lld\n", e, 15842000000LL/e);
        fflush(stderr);
    }
}
static inline int evalFlip(int i){
    int base=N+i;
    int ai2=-2*b[base];
    int delta=0;
    for(int k=1;k<N;k++){
        int dk=ai2*(b[base+k]+b[base-k]);
        d[k]=dk;
        delta += dk*(2*C[k]+dk);
    }
    return delta;
}
static inline void doFlip(int i){
    for(int k=1;k<N;k++) C[k]+=d[k];
    b[N+i]=-b[N+i];
}
static inline int deltaOf(int i){
    int base=N+i;
    int ai2=-2*b[base];
    int delta=0;
    for(int k=1;k<N;k++){
        int dk=ai2*(b[base+k]+b[base-k]);
        delta += dk*(2*C[k]+dk);
    }
    return delta;
}
static void steepestDescent(void){
    for(;;){
        int bi=-1, bd=0;
        for(int i=1;i<=N;i++){
            int dd=deltaOf(i);
            if(dd<bd){ bd=dd; bi=i; }
        }
        if(bi<0) break;
        evalFlip(bi); doFlip(bi);
    }
}
static void randomInit(void){
    for(int i=1;i<=N;i++) b[N+i] = (xr()&1)?1:-1;
    computeC();
}
static void perturbFromBest(int k){
    for(int i=1;i<=N;i++) b[N+i]=best_a[i];
    for(int t=0;t<k;t++){ int i=1+(int)(xr()%N); b[N+i]=-b[N+i]; }
    computeC();
}

static double now(void){
    struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t);
    return t.tv_sec + t.tv_nsec*1e-9;
}

int main(int argc,char**argv){
    double tlim = argc>1?atof(argv[1]):10.0;
    rs = argc>2?strtoull(argv[2],0,10):12345ULL;
    if(rs==0) rs=88172645463325252ULL;
    double T0 = argc>3?atof(argv[3]):8.0;
    double T1 = argc>4?atof(argv[4]):0.2;
    long long runLen = argc>5?atoll(argv[5]):2000000;
    double tstart=now();
    randomInit(); recordIfBest();
    long long cyc=0;
    while(1){
        double el = now()-tstart;
        if(el>=tlim) break;
        cyc++;
        if(bestE<(1LL<<59) && (xr()%5)!=0) perturbFromBest(1+(int)(xr()%10));
        else randomInit();
        long long e = energy();
        double logratio = log(T1/T0);
        for(long long s=0;s<runLen;s++){
            if((s&0xFFFF)==0){
                if(now()-tstart>=tlim) break;
            }
            double T = T0*exp(logratio*(double)s/(double)runLen);
            int i = 1+(int)(xr()%N);
            int delta = evalFlip(i);
            if(delta<=0 || ur() < exp(-(double)delta/T)){
                doFlip(i);
                e += delta;
            }
        }
        steepestDescent();
        recordIfBest();
    }
    fprintf(stderr,"cycles=%lld final best E=%lld score=%lld\n", cyc, bestE, 15842000000LL/bestE);
    return 0;
}
