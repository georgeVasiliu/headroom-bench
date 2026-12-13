#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 650
static int w[N+1], spf[N+1], pidx[N+1], primes[200], npr=0;
static int sgn[200], bsgn[200], f[N+1];
static unsigned long long rs;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double urand(){ return (rnd()>>11)*(1.0/9007199254740992.0); }
static long long evalE(void){
    long long t=1,E=w[1]; f[1]=1;
    for(int n=2;n<=N;n++){ f[n]=sgn[pidx[spf[n]]]*f[n/spf[n]]; t+=f[n]; E+=(long long)w[n]*t*t; }
    return E;
}
static long long trueE(void){
    long long E=0;
    for(int d=1;d<=N;d++){ long long t=0; for(int i=d;i<=N;i+=d){ t+=f[i]; E+=t*t; } }
    return E;
}
static void save(void){
    evalE(); /* sync f */
    FILE*o=fopen("/work/pbest.txt","w"); for(int m=1;m<=N;m++) fputc(f[m]==1?'+':'-',o); fputc('\n',o); fclose(o);
}
int main(int argc,char**argv){
    long long rounds=atoll(argv[1]), sa=atoll(argv[2]); double T=atof(argv[3]); int kickmax=atoi(argv[4]);
    rs=atoll(argv[5])*2654435761ULL+12345; if(!rs)rs=1;
    for(int m=1;m<=N;m++) w[m]=N/m;
    for(int n=2;n<=N;n++){ int p=1; for(int d=2;d*d<=n;d++) if(n%d==0){p=0;break;} if(p){pidx[n]=npr; primes[npr++]=n;} }
    for(int n=2;n<=N;n++) for(int i=0;i<npr;i++) if(n%primes[i]==0){ spf[n]=primes[i]; break; }
    /* load initial from file: derive prime signs from f values */
    { FILE*g=fopen(argv[6],"r"); int k=0,c; static int ff[N+1];
      while((c=fgetc(g))!=EOF) if(c=='+'||c=='-'){ if(k<N) ff[++k]=(c=='+')?1:-1; }
      fclose(g); if(k!=N){fprintf(stderr,"bad load\n");exit(1);} 
      for(int n=1;n<=N;n++) f[n]=ff[n];
      for(int i=0;i<npr;i++) sgn[i]=f[primes[i]];
    }
    long long E=evalE(); long long bestE=E; memcpy(bsgn,sgn,sizeof sgn);
    printf("init %lld true %lld\n",bestE,trueE()); fflush(stdout);
    for(long long r=0;r<rounds;r++){
        memcpy(sgn,bsgn,sizeof sgn); evalE();
        int k=1+(int)(rnd()%(unsigned)kickmax);
        for(int i=0;i<k;i++){ int j=(int)(rnd()%(unsigned)npr); sgn[j]=-sgn[j]; }
        E=evalE();
        double t2=T;
        for(long long it=0;it<sa;it++){
            int i=(int)(rnd()%(unsigned)npr); sgn[i]=-sgn[i];
            long long E2=evalE(); long long d=E2-E;
            if(d<=0||urand()<exp(-(double)d/t2)) E=E2; else sgn[i]=-sgn[i];
            t2*=0.99995;
        }
        int imp=1;
        while(imp){ imp=0; for(int i=0;i<npr;i++){ sgn[i]=-sgn[i]; long long E2=evalE(); if(E2<E){E=E2;imp=1;} else sgn[i]=-sgn[i]; } }
        if(E<bestE){ bestE=E; memcpy(bsgn,sgn,sizeof sgn); save();
            printf("r%lld E %lld true %lld\n",r,bestE,trueE()); fflush(stdout); }
    }
    printf("final %lld\n",bestE);
    return 0;
}
