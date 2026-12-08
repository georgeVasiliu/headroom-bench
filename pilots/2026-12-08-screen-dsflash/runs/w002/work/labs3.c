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
static int *hist;

static inline unsigned int xr(void){
    rs^=rs<<13; rs^=rs>>7; rs^=rs<<17;
    return (unsigned int)(rs>>32);
}
static inline double ur(void){ return (xr()>>8)*(1.0/16777216.0); }
static double now(void){
    struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t);
    return t.tv_sec + t.tv_nsec*1e-9;
}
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
static void recordIfBest(long long e){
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
static void steepestDescent(void){
    for(;;){
        int bi=-1, bd=0;
        for(int i=1;i<=N;i++){
            int base=N+i, ai2=-2*b[base], delta=0;
            for(int k=1;k<N;k++){
                int dk=ai2*(b[base+k]+b[base-k]);
                delta += dk*(2*C[k]+dk);
            }
            if(delta<bd){ bd=delta; bi=i; }
        }
        if(bi<0) break;
        evalFlip(bi); doFlip(bi);
    }
}
static void randomInit(void){
    for(int i=1;i<=N;i++) b[N+i] = (xr()&1)?1:-1;
    computeC();
}
static int loadBest(const char*path){
    FILE*f=fopen(path,"r"); if(!f) return 0;
    int i=1,c,n=0;
    while((c=fgetc(f))!=EOF && i<=N){ if(c=='+'){b[N+i]=1;i++;n++;} else if(c=='-'){b[N+i]=-1;i++;n++;} }
    fclose(f);
    if(n<N) return 0;
    for(int j=1;j<=N;j++) best_a[j]=b[N+j];
    computeC();
    bestE=energy();
    return 1;
}

int main(int argc,char**argv){
    double tlim = argc>1?atof(argv[1]):10.0;
    rs = argc>2?strtoull(argv[2],0,10):12345ULL;
    if(rs==0) rs=88172645463325252ULL;
    long Lh = argc>3?atol(argv[3]):10000;
    int mode = argc>4?atoi(argv[4]):0; /* 0=LAHC 1=SA */
    double T0 = argc>5?atof(argv[5]):200.0;
    double T1 = argc>6?atof(argv[6]):0.5;
    hist = malloc(sizeof(int)*(size_t)Lh);
    double tstart=now();
    int warm = loadBest("/work/best.txt");
    if(!warm){ randomInit(); bestE=energy(); for(int j=1;j<=N;j++) best_a[j]=b[N+j]; saveBest(); }
    fprintf(stderr,"start E=%lld\n",bestE); fflush(stderr);
    long long E=energy();
    if(mode==0){
        randomInit(); E=energy();
        for(long v=0;v<Lh;v++) hist[v]=(int)E;
        long long s=0;
        for(;;){
            if((s&0xFFFF)==0 && now()-tstart>=tlim) break;
            long v=s%Lh;
            int i=1+(int)(xr()%N);
            int delta=evalFlip(i);
            long long En=E+delta;
            if(En<=E || En<=hist[v]){ doFlip(i); E=En; }
            if(E<hist[v]) hist[v]=(int)E;
            s++;
            if(E<bestE) recordIfBest(E);
        }
    } else {
        /* SA with cyclic cooling, reheating from best */
        long long runLen = Lh;
        long long s=0;
        double lr=log(T1/T0);
        long long cyc=0;
        while(1){
            if(now()-tstart>=tlim) break;
            cyc++;
            if(bestE<(1LL<<59) && cyc>1){
                int k=1+(int)(xr()%8);
                for(int j=1;j<=N;j++) b[N+j]=best_a[j];
                for(int t=0;t<k;t++){ int ii=1+(int)(xr()%N); b[N+ii]=-b[N+ii]; }
                computeC();
            } else randomInit();
            E=energy();
            for(long long t=0;t<runLen;t++){
                if((t&0xFFFF)==0 && now()-tstart>=tlim) break;
                double T=T0*exp(lr*(double)t/(double)runLen);
                int i=1+(int)(xr()%N);
                int delta=evalFlip(i);
                if(delta<=0 || ur()<exp(-(double)delta/T)){ doFlip(i); E+=delta; }
            }
            steepestDescent(); E=energy();
            if(E<bestE) recordIfBest(E);
        }
    }
    fprintf(stderr,"final best E=%lld score=%lld\n", bestE, 15842000000LL/bestE);
    return 0;
}
