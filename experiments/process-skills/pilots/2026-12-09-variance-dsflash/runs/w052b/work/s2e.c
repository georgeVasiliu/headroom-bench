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
static inline int rnd(int n){ return (int)(ur()*n); }
static double now(){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }
static long long bestE; static int best[N];
static void compute(){ for(int k=1;k<N;k++){int c=0; for(int i=0;i+k<N;i++) c+=a[i]*a[i+k]; C[k]=c;} E=0; for(int k=1;k<N;k++) E+=(long long)C[k]*C[k]; }
static void savebest(const char*p){ FILE*f=fopen(p,"w"); for(int i=0;i<N;i++) fputc(a[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
static void setbest(const char*p){ if(E<bestE){bestE=E; memcpy(best,a,sizeof(a)); savebest(p);} }
static long long dvec(int i,int*d){
  int ai=a[i]; long long dE=0;
  for(int k=1;k<N;k++){ int s=0; if(i+k<N) s+=a[i+k]; if(i-k>=0) s+=a[i-k];
    int dd=-2*ai*s; d[k]=dd; int nc=C[k]+dd; dE+=(long long)nc*nc-(long long)C[k]*C[k]; }
  return dE;
}
static void app(int i,int*d){ for(int k=1;k<N;k++) C[k]+=d[k]; a[i]=-a[i]; }
static int fv; // number of free vars
// flip free variable j (skew mode: indices j and N-1-j)
static long long flipFree(int j,int*d1,int*d2,int *i1,int *i2,int apply){
  if(fv==N){ *i1=j; *i2=-1; return dvec(j,d1); }
  int m=N-1-j; int sign = (j&1)? -1: 1;
  // a[m] should equal sign*a[j]
  *i1=j; *i2=m;
  long long dE=dvec(j,d1);
  if(apply){ app(j,d1); }
  // now evaluate flip at m: flipping a[m] flips a[j] too (sign relation)
  long long dE2=dvec(m,d2);
  return dE+dE2;
}
int main(int argc,char**argv){
  double tlimit=atof(argv[1]); long long seed=atoll(argv[2]);
  int mode=atoi(argv[3]);
  double T0=atof(argv[4]), T1=atof(argv[5]); long long perrun=atoll(argv[6]);
  const char*outp=argv[7];
  st=seed*2654435761ULL+12345; if(!st) st=88172645463325252ULL;
  bestE=1LL<<60;
  fv = (mode==0)? N : (N/2);
  double t0=now(); long long runs=0; double lastrep=0;
  int d1[N],d2[N];
  while(now()-t0<tlimit){
    if(runs==0||bestE==1LL<<60){ for(int i=0;i<N;i++) a[i]=(xr()&1)?1:-1;
      if(fv!=N) for(int j=0;j<fv;j++) a[N-1-j]=(j&1)?-a[j]:a[j];
    } else { memcpy(a,best,sizeof(a)); int p=1+rnd(4); for(int q=0;q<p;q++){ int j=rnd(fv); if(fv==N){a[j]=-a[j];} else { a[j]=-a[j]; a[N-1-j]=(j&1)?-a[j]:a[j]; } } }
    compute();
    double T=T0, decay=pow(T1/T0,1.0/(double)perrun);
    for(long long it=0; it<perrun; it++){
      int j=rnd(fv), i1,i2; long long dE=flipFree(j,d1,d2,&i1,&i2,1);
      if(dE<=0 || ur()<exp(-(double)dE/T)){
        if(i2<0){ app(i1,d1); } else { app(i2,d2); }
        E+=dE; setbest(outp);
      } else { if(i2>=0) app(i1,d1); } // undo: apply the flip back
      T*=decay;
      if(it<5000){ long long Es=E; compute(); if(Es!=E){fprintf(stderr,"MM it=%lld acc? dE=%lld Es=%lld rec=%lld j=%d i2=%d\n",it,dE,Es,E,j,i2); return 1;} E=Es; }
      if(now()-t0>lastrep+10){ lastrep=now()-t0; fprintf(stderr,"t=%.0f runs=%lld bestE=%lld merit=%.3f\n",lastrep,runs,bestE,(double)N*N/(2.0*(double)bestE)); }
    }
    runs++;
  }
  fprintf(stderr,"FINAL runs=%lld bestE=%lld merit=%.4f\n",runs,bestE,(double)N*N/(2.0*(double)bestE));
  return 0;
}
