#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <limits.h>

#define N 178
#define M (2*N)

static int b[3*N+8];
static int C[N];
static int CK[M+4];
static int dl[N+1];
static long long tabu[N+1];
static int best_a[N+1];
static long long bestE = (1LL<<60);
static unsigned long long rs;

static inline unsigned int xr(void){
    rs^=rs<<13; rs^=rs>>7; rs^=rs<<17;
    return (unsigned int)(rs>>32);
}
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
    CK[N]=0;
    for(int m=1;m<M;m++) CK[m]=C[m>N?m-N:N-m];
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
static void computeDeltas(void){
    const int c4 = 4*(N-1);
    for(int i=1;i<=N;i++){
        int base=N+i;
        const int *p=&b[N+1];
        const int *q=&CK[N+1-i];
        int S=0;
        for(int j=0;j<N;j++) S += q[j]*p[j];
        int T=0;
        int lim = (i-1<N-i)?(i-1):(N-i);
        for(int k=1;k<=lim;k++) T += b[base+k]*b[base-k];
        dl[i] = -4*b[base]*S + c4 + 8*T;
    }
}
static void flip(int i){
    int base=N+i;
    int ai=b[base];
    for(int k=1;k<N;k++){
        int dk = -2*ai*(b[base+k]+b[base-k]);
        C[k]+=dk;
        CK[N-k]=C[k]; CK[N+k]=C[k];
    }
    b[base]=-ai;
}
static void randomInit(void){
    for(int i=1;i<=N;i++) b[N+i] = (xr()&1)?1:-1;
    computeC();
}
static void fromBestPerturb(int k){
    for(int i=1;i<=N;i++) b[N+i]=best_a[i];
    for(int t=0;t<k;t++){ int i=1+(int)(xr()%N); b[N+i]=-b[N+i]; }
    computeC();
}

int main(int argc,char**argv){
    double tlim = argc>1?atof(argv[1]):10.0;
    rs = argc>2?strtoull(argv[2],0,10):12345ULL;
    if(rs==0) rs=88172645463325252ULL;
    int tbase = argc>3?atoi(argv[3]):8;
    int trand = argc>4?atoi(argv[4]):12;
    long long stuck = argc>5?atoll(argv[5]):20000;
    int pert = argc>6?atoi(argv[6]):6;
    double tstart=now();
    randomInit();
    long long E = energy();
    recordIfBest(E);
    for(int i=1;i<=N;i++) tabu[i]=0;
    long long iter=0, lastImp=0, restarts=0;
    while(1){
        if((iter&255)==0 && now()-tstart>=tlim) break;
        computeDeltas();
        int bi=-1; long long bv=LLONG_MAX;
        for(int i=1;i<=N;i++){
            long long nv = E + dl[i];
            if(tabu[i] > iter && nv >= bestE) continue;
            if(nv < bv){ bv=nv; bi=i; }
        }
        if(bi<0){
            for(int i=1;i<=N;i++){ long long nv=E+dl[i]; if(nv<bv){bv=nv;bi=i;} }
        }
        flip(bi);
        E = bv;
        if(iter<20000 && (iter%97)==0){ long long ee=energy(); if(ee!=E){ fprintf(stderr,"MISMATCH tracked=%lld real=%lld iter=%lld\n",E,ee,iter); return 1;} }
        if((iter%200000)==0){ fprintf(stderr,"iter=%lld E=%lld best=%lld\n",iter,E,bestE); fflush(stderr);}
        tabu[bi] = iter + tbase + (long long)(xr()%(unsigned)trand);
        iter++;
        if(E<bestE){ recordIfBest(E); lastImp=iter; }
        if(iter-lastImp > stuck){
            restarts++;
            fromBestPerturb(1+(int)(xr()%(unsigned)pert));
            E = energy();
            for(int i=1;i<=N;i++) tabu[i]=0;
            lastImp=iter;
        }
    }
    fprintf(stderr,"iters=%lld restarts=%lld best E=%lld score=%lld\n", iter, restarts, bestE, 15842000000LL/bestE);
    return 0;
}
