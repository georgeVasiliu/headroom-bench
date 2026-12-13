#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 650
static int w[N+1], spf[N+1], pidx[N+1], primes[200], npr=0;
static int sgn[200], f[N+1], bf[N+1];
static unsigned long long rs;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double urand(){ return (rnd()>>11)*(1.0/9007199254740992.0); }
static long long evalE(void){
    long long t=0,E=0; f[1]=1; t=1; E=(long long)w[1];
    for(int n=2;n<=N;n++){ f[n]=sgn[pidx[spf[n]]]*f[n/spf[n]]; t+=f[n]; E+=(long long)w[n]*t*t; }
    return E;
}
static long long trueE(void){
    long long E=0;
    for(int d=1;d<=N;d++){ long long t=0; for(int i=d;i<=N;i+=d){ t+=f[i]; E+=t*t; } }
    return E;
}
int main(int argc,char**argv){
    long long iters=atoll(argv[1]); double T0=atof(argv[2]),T1=atof(argv[3]); int restarts=atoi(argv[4]);
    rs=atoll(argv[5])*2654435761ULL+12345; if(!rs)rs=1;
    const char*out=argv[6];
    for(int m=1;m<=N;m++) w[m]=N/m;
    for(int n=2;n<=N;n++){ int p=1; for(int d=2;d*d<=n;d++) if(n%d==0){p=0;break;} if(p){ pidx[n]=npr; primes[npr++]=n; } }
    for(int n=2;n<=N;n++){ for(int i=0;i<npr;i++){ int p=primes[i]; if(n%p==0){ spf[n]=p; break; } } }
    printf("npr=%d\n",npr);
    long long Ebest=1LL<<60;
    for(int r=0;r<restarts;r++){
        for(int i=0;i<npr;i++) sgn[i]=(rnd()&1)?1:-1;
        long long E=evalE();
        if(r==0){ printf("check formula %lld true %lld\n",E,trueE()); }
        double cool=pow(T1/T0,1.0/(double)iters), T=T0;
        for(long long it=0;it<iters;it++){
            int i=(int)(rnd()%(unsigned)npr); sgn[i]=-sgn[i];
            long long E2=evalE(); long long d=E2-E;
            if(d<=0 || urand()<exp(-(double)d/T)) E=E2; else sgn[i]=-sgn[i];
            T*=cool;
        }
        /* greedy descent on primes */
        evalE();
        int imp=1;
        while(imp){ imp=0;
            for(int i=0;i<npr;i++){ sgn[i]=-sgn[i]; long long E2=evalE(); if(E2<E){E=E2;imp=1;} else sgn[i]=-sgn[i]; } }
        if(E<Ebest){ Ebest=E; memcpy(bf,f,sizeof f);
            FILE*o=fopen(out,"w"); for(int m=1;m<=N;m++) fputc(bf[m]==1?'+':'-',o); fputc('\n',o); fclose(o);
            printf("r%d E=%lld true=%lld\n",r,Ebest,trueE()); fflush(stdout); }
    }
    printf("best %lld\n",Ebest);
    return 0;
}
