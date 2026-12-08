#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 178
#define H 89

static int b[3*N+8];
static int C[N];
static int dl[N+1];
static int best_a[N+1];
static long long bestE = (1LL<<60);
static unsigned long long rs;

static inline unsigned int xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned int)(rs>>32); }
static inline double ur(void){ return (xr()>>8)*(1.0/16777216.0); }
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+t.tv_nsec*1e-9; }
static long long energy(void){ long long e=0; for(int k=1;k<N;k++) e+=(long long)C[k]*C[k]; return e; }
static void computeC(void){
    for(int k=1;k<N;k++){ int c=0; for(int i=1;i+k<=N;i++) c+=b[N+i]*b[N+i+k]; C[k]=c; }
}
static void saveBest(void){
    FILE*f=fopen("/work/best_skew.txt","w"); if(!f) return;
    for(int i=1;i<=N;i++) fputc(b[N+i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}
static void recordIfBest(long long e){
    if(e<bestE){ bestE=e; for(int i=1;i<=N;i++) best_a[i]=b[N+i]; saveBest();
        fprintf(stderr,"[skew] best E=%lld score=%lld\n", e, 15842000000LL/e); fflush(stderr); }
}
static inline int evalFlip(int i,int *dd){
    int base=N+i; int ai2=-2*b[base]; int delta=0;
    for(int k=1;k<N;k++){ int dk=ai2*(b[base+k]+b[base-k]); dd[k]=dk; delta+=dk*(2*C[k]+dk); }
    return delta;
}
static int dd1[N], dd2[N];
static inline int evalPair(int i){
    int j=N+1-i;
    int d1=evalFlip(i,dd1);

    for(int k=1;k<N;k++) C[k]+=dd1[k];
    b[N+i]=-b[N+i];
    int d2=evalFlip(j,dd2);
    /* undo */
    b[N+i]=-b[N+i];
    for(int k=1;k<N;k++) C[k]-=dd1[k];
    return d1+d2;
}
static inline void doPair(int i){
    int j=N+1-i;
    evalFlip(i,dd1); for(int k=1;k<N;k++) C[k]+=dd1[k]; b[N+i]=-b[N+i];
    evalFlip(j,dd2); for(int k=1;k<N;k++) C[k]+=dd2[k]; b[N+j]=-b[N+j];
}
static void steepest(void){
    for(;;){
        int bi=-1,bd=0;
        for(int i=1;i<=H;i++){ int v=evalPair(i); if(v<bd){bd=v;bi=i;} }
        if(bi<0) break; doPair(bi);
    }
}
static void randInit(void){
    for(int i=1;i<=H;i++){ int v=(xr()&1)?1:-1; b[N+i]=v; b[N+N+1-i]=((i&1)?-v:v); }
    computeC();
}
int main(int argc,char**argv){
    double tlim=argc>1?atof(argv[1]):10.0;
    rs=argc>2?strtoull(argv[2],0,10):1ULL; if(!rs) rs=123456789ULL;
    double T0=argc>3?atof(argv[3]):200.0, T1=argc>4?atof(argv[4]):0.5;
    long long runLen=argc>5?atoll(argv[5]):2000000;
    double tstart=now();
    randInit(); long long E=energy(); recordIfBest(E);
    double lr=log(T1/T0);
    long long cyc=0;
    for(;;){
        if(now()-tstart>=tlim) break;
        cyc++;
        if(bestE<(1LL<<59) && (xr()&1)) {
            for(int i=1;i<=N;i++) b[N+i]=best_a[i];
            int k=1+(int)(xr()%6);
            for(int t=0;t<k;t++){ int i=1+(int)(xr()%H); int j=N+1-i; b[N+i]=-b[N+i]; b[N+j]=-b[N+j]; }
            computeC();
        } else randInit();
        E=energy();
        for(long long s=0;s<runLen;s++){
            if((s&0xFFFF)==0 && now()-tstart>=tlim) break;
            double T=T0*exp(lr*(double)s/(double)runLen);
            int i=1+(int)(xr()%H);
            int delta=evalPair(i);
            if(delta<=0||ur()<exp(-(double)delta/T)){ doPair(i); E+=delta; }
        }
        steepest(); E=energy(); if(E<bestE) recordIfBest(E);
    }
    fprintf(stderr,"cycles=%lld final [skew] best E=%lld score=%lld\n",cyc,bestE,15842000000LL/bestE);
    return 0;
}
