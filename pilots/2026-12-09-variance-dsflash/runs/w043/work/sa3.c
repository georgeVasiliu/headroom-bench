#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define MAXN 2048
static int N;
static int x[MAXN+1];
static int divs[MAXN+1][64];
static int ndiv[MAXN+1];
static long long Ec[MAXN+1];
static long long E;
static int bestx[MAXN+1];
static long long bestE;
static double now(void){ return (double)clock()/CLOCKS_PER_SEC; }
static long long contrib(int d){
    long long t=0,s=0;
    for(int i=d;i<=N;i+=d){ s+=x[i]; t+=s*s; }
    return t;
}
static void full(void){ E=0; for(int d=1;d<=N;d++){ Ec[d]=contrib(d); E+=Ec[d]; } }
static unsigned long long rs;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double ur(void){ return (xr()>>11)*(1.0/9007199254740992.0); }
static inline int ri(int n){ return (int)(xr()%(unsigned long long)n); }
static inline long long tryflip(int p, double T){
    int nd=ndiv[p]; long long oldv[64]; int dd[64];
    for(int j=0;j<nd;j++){ dd[j]=divs[p][j]; oldv[j]=Ec[dd[j]]; }
    x[p]=-x[p]; long long delta=0;
    for(int j=0;j<nd;j++){ long long nv=contrib(dd[j]); delta+=nv-oldv[j]; Ec[dd[j]]=nv; }
    if(delta<=0 || ur()<exp(-(double)delta/T)){ E+=delta; return delta; }
    x[p]=-x[p]; for(int j=0;j<nd;j++) Ec[dd[j]]=oldv[j];
    return 0;
}
static int perm[MAXN+1];
static void localsearch(void){
    int improved=1;
    while(improved){ improved=0;
        for(int i=1;i<=N;i++) perm[i]=i;
        for(int i=N;i>1;i--){ int j=1+ri(i); int t=perm[i];perm[i]=perm[j];perm[j]=t; }
        for(int k=1;k<=N;k++){ int p=perm[k]; int nd=ndiv[p]; long long oldv[64]; int dd[64];
            for(int j=0;j<nd;j++){ dd[j]=divs[p][j]; oldv[j]=Ec[dd[j]]; }
            x[p]=-x[p]; long long delta=0;
            for(int j=0;j<nd;j++){ long long nv=contrib(dd[j]); delta+=nv-oldv[j]; Ec[dd[j]]=nv; }
            if(delta<0){ E+=delta; improved=1; }
            else { x[p]=-x[p]; for(int j=0;j<nd;j++) Ec[dd[j]]=oldv[j]; }
        }
    }
}
int main(int argc,char**argv){
    double TL=atof(argv[1]); rs=strtoull(argv[2],0,10); N=atoi(argv[3]);
    double TSTART=argc>4?atof(argv[4]):40000.0;
    if(!rs) rs=88172645463325252ULL;
    for(int d=1;d<=N;d++){ ndiv[d]=0; for(int k=1;k<=d;k++) if(d%k==0) divs[d][ndiv[d]++]=k; }
    bestE=(long long)1e18; double t0=now(); int rounds=0;
    while(now()-t0<TL){
        int ph=ri(2);
        for(int i=1;i<=N;i++) x[i]=((i+ph)&1)?1:-1;
        int nf=ri(20); for(int k=0;k<nf;k++){int p=1+ri(N); x[p]=-x[p];}
        full();
        double T0c=TSTART*(0.5+ur()), T1c=0.5;
        long long steps=(long long)4000000*(long long)N/650;
        double T=T0c, cool=pow(T1c/T0c,1.0/(double)steps);
        for(long long it=0; it<steps; it++){ tryflip(1+ri(N),T); T*=cool; if((it&0xFFFF)==0&&now()-t0>TL) break; }
        localsearch();
        if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(int)*(N+1)); rounds++;
            fprintf(stderr,"  E=%lld t=%.1f\n",bestE,now()-t0); fflush(stderr);
            FILE*f=fopen("best_gen.txt","w"); for(int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
        }
    }
    long long lb=0; for(int d=1;d<=N;d++){ int n=N/d; lb += (n+1)/2; }
    printf("N=%d bestE=%lld lb=%lld ratio=%.3f\n",N,bestE,lb,(double)bestE/lb);
    return 0;
}
