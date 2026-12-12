#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>

#define N 650
static int A[N*N];
static int xs[N];
static long long h[N];

static unsigned long long rs;
static inline unsigned long long rnd64(void){ unsigned long long z=(rs+=0x9E3779B97F4A7C15ULL); z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL; z=(z^(z>>27))*0x94D049BB133111EBULL; return z^(z>>31);}
static inline int rndint(int n){ return (int)(rnd64()%(unsigned long long)n); }
static inline double rndd(void){ return (rnd64()>>11)*(1.0/9007199254740992.0); }
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }

static long long computeE_direct(void){
    long long E=0;
    for(int d=1;d<=N;d++){ long long s=0; for(int i=d;i<=N;i+=d){ s+=xs[i-1]; E+=s*s; } }
    return E;
}
static void setH(void){ for(int i=0;i<N;i++){ long long r=0; const int*Ai=A+i*N; for(int j=0;j<N;j++) r+=(long long)Ai[j]*xs[j]; h[i]=r; } }
static inline void applyFlip(int i){
    int xi=xs[i]; const int*Ai=A+i*N;
    for(int j=0;j<N;j++) h[j]-= 2*xi*(long long)Ai[j];
    xs[i]=-xi;
}
static long long bestE; static char bests[N+1];
static void saveBest(void){ FILE*f=fopen("/work/best.txt","w"); if(!f)return; for(int i=0;i<N;i++) fputc(bests[i]?'+':'-',f); fputc('\n',f); fclose(f); }
static void noteBest(long long E){ if(E<bestE){ bestE=E; for(int k=0;k<N;k++) bests[k]=xs[k]>0; saveBest(); fprintf(stderr,"best %lld t=%.1f\n",bestE,now()); } }

int main(int argc,char**argv){
    double timelimit = argc>1?atof(argv[1]):20.0;
    rs = argc>2?strtoull(argv[2],0,10):12345ULL;
    int mode = argc>3?atoi(argv[3]):0; // 0 = LAHC, 1 = SA
    const char* initf = argc>4?argv[4]:"";
    memset(A,0,sizeof(A));
    for(int d=1;d<=N;d++){ int q=N/d;
        for(int i=d;i<=N;i+=d) for(int j=d;j<=N;j+=d){ int mx=i>j?i:j; A[(i-1)*N+(j-1)] += q - mx/d + 1; } }
    if(initf[0]){ FILE*f=fopen(initf,"r"); int k=0,c; while((c=fgetc(f))!=EOF&&k<N){ if(c=='+')xs[k++]=1; else if(c=='-')xs[k++]=-1;} fclose(f); if(k!=N){fprintf(stderr,"bad init\n");return 1;} }
    else { for(int i=0;i<N;i++) xs[i]=(rnd64()&1)?1:-1; }
    long long E=computeE_direct(); setH();
    bestE=E; for(int i=0;i<N;i++) bests[i]=xs[i]>0; saveBest();
    fprintf(stderr,"init E=%lld\n",E);
    double t0=now();
    long long iters=0;
    if(mode==0){
        int L=argc>5?atoi(argv[5]):3000;
        long long *hist=malloc(sizeof(long long)*L);
        for(int i=0;i<L;i++) hist[i]=E;
        int v=0;
        while(1){ if((iters&0xFFFF)==0 && now()-t0>timelimit) break; iters++;
            int i=rndint(N); long long delta=-4*xs[i]*(h[i]-A[i*N+i]*xs[i]); long long nE=E+delta;
            if(nE<=hist[v]||nE<=E){ applyFlip(i); E=nE; if(E<bestE) noteBest(E); }
            hist[v]=E; v++; if(v==L)v=0; }
    } else {
        // SA with geometric cooling in "sweeps"
        double T0=argc>5?atof(argv[5]):6.0, T1=argc>6?atof(argv[6]):0.05;
        double est=timelimit; // assume we do sweeps until time
        // adaptive: do sweeps, each sweep 650 random moves, T from T0 to T1 over total time
        long long sweep=0;
        while(1){
            if(now()-t0>timelimit) break;
            double frac=(now()-t0)/timelimit; if(frac>1)frac=1;
            double T=T0*pow(T1/T0,frac);
            double invT=1.0/T;
            for(int s=0;s<N;s++){ iters++;
                int i=rndint(N); long long delta=-4*xs[i]*(h[i]-A[i*N+i]*xs[i]);
                if(delta<=0 || rndd()<exp(-delta*invT)){ applyFlip(i); E+=delta; if(E<bestE) noteBest(E); }
            }
            sweep++;
        }
    }
    int improved=1;
    while(improved){ improved=0;
        for(int i=0;i<N;i++){ long long delta=-4*xs[i]*(h[i]-A[i*N+i]*xs[i]);
            if(delta<0){ applyFlip(i); E+=delta; improved=1; } } }
    if(E<bestE) noteBest(E);
    fprintf(stderr,"final best=%lld E_now=%lld iters=%lld time=%.1f\n",bestE,E,iters,now()-t0);
    printf("%lld\n",bestE);
    return 0;
}
