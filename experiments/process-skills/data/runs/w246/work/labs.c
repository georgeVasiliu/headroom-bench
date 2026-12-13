#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <time.h>

#define N 178
static int a[N];
static int C[N];
static long long E;
static uint64_t rs;
static inline uint64_t xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double urand(void){ return (double)(xr()>>11)*(1.0/9007199254740992.0); }
static inline int rndN(void){ return (int)(xr()%(uint64_t)N); }

static void initC(void){
  E=0;
  for(int k=1;k<N;k++){ int c=0; for(int i=0;i+k<N;i++) c+=a[i]*a[i+k]; C[k]=c; E+=(long long)c*c; }
}
static inline void flip(int i){
  int ai=a[i];
  for(int k=1;k<N-i;k++) C[k]-=2*ai*a[i+k];
  for(int k=1;k<=i;k++) C[k]-=2*a[i-k]*ai;
  a[i]=-ai;
}
static inline int deltaof(int i){
  int ai=a[i], s=0, m = i<N-1-i?i:N-1-i;
  for(int k=1;k<N-i;k++) s+=C[k]*a[i+k];
  for(int k=1;k<=i;k++) s+=C[k]*a[i-k];
  int q=N-1-2*m;
  for(int k=1;k<=m;k++) if(a[i+k]==a[i-k]) q+=4;
  return 4*q-4*ai*s;
}
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }

static int best[N]; static long long bestE=1LL<<62;
static double T0,Tmin,alpha,tlimit,t0;
static const char*out;
static long long iters=0;

static void savebest(void){
  FILE*f=fopen(out,"w");
  for(int i=0;i<N;i++) fputc(best[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
  fprintf(stderr,"[%.1fs] newbest E=%lld F=%.4f\n", now()-t0, bestE, (double)N*N/(2.0*bestE));
}
static void record(void){
  if(E<bestE){ bestE=E; memcpy(best,a,sizeof(a)); savebest(); }
}

int main(int argc,char**argv){
  uint64_t seed = argc>1?strtoull(argv[1],0,10):12345;
  T0 = argc>2?atof(argv[2]):30.0;
  Tmin = argc>3?atof(argv[3]):0.5;
  alpha = argc>4?atof(argv[4]):0.995;
  tlimit = argc>5?atof(argv[5]):10.0;
  out = argc>6?argv[6]:"/work/best.txt";
  t0=now();
  rs = seed*2654435761u + 1; if(!rs) rs=88172645463325252ULL;
  for(int i=0;i<64;i++) xr();
  long long runs=0;
  while(now()-t0 < tlimit){
    for(int i=0;i<N;i++) a[i]= (xr()&1)?1:-1;
    initC(); record();
    double T=T0;
    while(T>Tmin){
      for(int s=0;s<N;s++){
        int i=rndN();
        int d=deltaof(i);
        if(d<=0 || urand()<exp(-(double)d/T)){ flip(i); E+=d; if(E<bestE) record(); }
      }
      iters+=N;
      T*=alpha;
    }
    runs++;
  }
  fprintf(stderr,"runs=%lld iters=%lld bestE=%lld F=%.4f time=%.1f\n",runs,iters,bestE,(double)N*N/(2.0*bestE),now()-t0);
  return 0;
}
