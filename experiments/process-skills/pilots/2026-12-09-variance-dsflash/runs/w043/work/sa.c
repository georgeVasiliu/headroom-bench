#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650
static int x[N+1];
static int divs[N+1][32];
static int ndiv[N+1];
static long long Ec[N+1];
static long long E;

static long long contrib(int d){
    long long t=0,s=0;
    for(int i=d;i<=N;i+=d){ s+=x[i]; t+=s*s; }
    return t;
}
static void full(void){
    E=0;
    for(int d=1;d<=N;d++){ Ec[d]=contrib(d); E+=Ec[d]; }
}

static unsigned long long rs;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double ur(void){ return (xr()>>11)*(1.0/9007199254740992.0); }
static inline int ri(int n){ return (int)(xr()%(unsigned long long)n); }

static int bestx[N+1];
static long long bestE;

static double now(void){ return (double)clock()/CLOCKS_PER_SEC; }

int main(int argc,char**argv){
    double TL = argc>1? atof(argv[1]) : 10.0;
    rs = argc>2? strtoull(argv[2],0,10) : 12345;
    if(!rs) rs=88172645463325252ULL;
    for(int d=1;d<=N;d++){ ndiv[d]=0; for(int k=1;k<=d;k++) if(d%k==0) divs[d][ndiv[d]++]=k; }

    bestE = (long long)1e18;
    double t0=now();
    int rounds=0;
    while(now()-t0 < TL){
        /* random init: alternating with random phase, then random flips */
        int ph = ri(2);
        for(int i=1;i<=N;i++) x[i] = ((i+ph)&1)? 1 : -1;
        int nf = ri(80);
        for(int k=0;k<nf;k++){ int p=1+ri(N); x[p]=-x[p]; }
        full();
        double T0 = 8.0 + 12.0*ur();
        double T1 = 0.15;
        int steps = 400000;
        double T=T0;
        double cool = pow(T1/T0, 1.0/steps);
        for(int it=0; it<steps; it++){
            int p = 1+ri(N);
            long long delta=0;
            int nd=ndiv[p];
            long long oldv[32]; int dd[32];
            for(int j=0;j<nd;j++){ dd[j]=divs[p][j]; oldv[j]=Ec[dd[j]]; }
            x[p] = -x[p];
            for(int j=0;j<nd;j++){ long long nv=contrib(dd[j]); delta += nv-oldv[j]; Ec[dd[j]]=nv; }
            if(delta<=0 || ur() < exp(-(double)delta/T)){
                E += delta;
                if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x));
                    fprintf(stderr,"[%d] E=%lld t=%.1f\n", rounds, bestE, now()-t0); fflush(stderr);}
            } else {
                x[p] = -x[p];
                for(int j=0;j<nd;j++) Ec[dd[j]]=oldv[j];
            }
            T*=cool;
            if(now()-t0>TL) break;
        }
        rounds++;
    }
    fprintf(stderr,"best E=%lld\n",bestE);
    for(int i=1;i<=N;i++) putchar(bestx[i]>0?'+':'-');
    putchar('\n');
    return 0;
}
