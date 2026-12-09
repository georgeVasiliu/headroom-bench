#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 178
static int a[N], C[N];
static long long E;
static unsigned long long st;
static inline unsigned long long xr(){ st^=st<<13; st^=st>>7; st^=st<<17; return st; }
static inline double ur(){ return (xr()>>11)*(1.0/9007199254740992.0); }
static double now(){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }
static void compute(){ for(int k=1;k<N;k++){int c=0; for(int i=0;i+k<N;i++) c+=a[i]*a[i+k]; C[k]=c;} E=0; for(int k=1;k<N;k++) E+=(long long)C[k]*C[k]; }
static long long bestE; static int best[N];
static void savebest(const char*p){ FILE*f=fopen(p,"w"); for(int i=0;i<N;i++) fputc(a[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
static void setbest(){ if(E<bestE){bestE=E; memcpy(best,a,sizeof(a)); savebest("/work/best.txt");} }
int main(int argc,char**argv){
  double tlimit=atof(argv[1]); long long seed=atoll(argv[2]);
  double T0=atof(argv[3]), T1=atof(argv[4]); long long perrun=atoll(argv[5]);
  st = seed*2654435761ULL+12345; if(!st) st=88172645463325252ULL;
  bestE=1LL<<60;
  double t0=now();
  long long runs=0;
  while(now()-t0<tlimit){
    // start: random or from best with perturbation
    if(runs==0 || bestE==1LL<<60){ for(int i=0;i<N;i++) a[i]=(xr()&1)?1:-1; }
    else { memcpy(a,best,sizeof(a)); int p=1+(int)(ur()*6); for(int j=0;j<p;j++){int i=(int)(ur()*N); if(i>=N)i=N-1; a[i]=-a[i];} }
    compute();
    double T=T0;
    double decay=pow(T1/T0, 1.0/(double)perrun);
    for(long long it=0; it<perrun; it++){
      int i=(int)(ur()*N); if(i>=N)i=N-1;
      int ai=a[i]; long long dE=0; int d[N];
      for(int k=1;k<N;k++){
        int s=0; if(i+k<N) s+=a[i+k]; if(i-k>=0) s+=a[i-k];
        int dd=-2*ai*s; d[k]=dd; int nc=C[k]+dd; dE+=(long long)nc*nc-(long long)C[k]*C[k];
      }
      if(dE<=0 || ur()<exp(-(double)dE/T)){
        for(int k=1;k<N;k++) C[k]+=d[k];
        a[i]=-ai; E+=dE;
        setbest();
      }
      T*=decay;
    }
    runs++;
  }
  fprintf(stderr,"runs=%lld bestE=%lld merit=%f time=%f\n",runs,bestE,(double)N*N/(2.0*(double)bestE), now()-t0);
  printf("%lld\n",bestE);
  return 0;
}
