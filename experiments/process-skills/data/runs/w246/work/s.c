#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <time.h>
#include <limits.h>

#define N 178
static int a[N], C[N];
static long long E;
static uint64_t rs;
static inline uint64_t xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double urand(void){ return (double)(xr()>>11)*(1.0/9007199254740992.0); }
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }

static void initC(void){ E=0; for(int k=1;k<N;k++){ int c=0; for(int i=0;i+k<N;i++) c+=a[i]*a[i+k]; C[k]=c; E+=(long long)c*c; } }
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
// skew: flip pair (i, N-1-i) with sign relation. returns delta
static int skewmask[N];
static inline int flipskew(int i){
  int j=N-1-i; int d=deltaof(i); flip(i); int d2=deltaof(j); flip(j); E+=d+d2; return d+d2;
}
static inline int deltaskew(int i){ // delta of flipping pair without doing it: simulate
  int j=N-1-i; int d1=deltaof(i); flip(i); int d2=deltaof(j); flip(j); return d1+d2;
}

static int best[N]; static long long bestE=1LL<<62;
static double t0; static const char*out;
static long long bestiter=0, iters=0;
static void savebest(void){
  FILE*f=fopen(out,"w");
  for(int i=0;i<N;i++) fputc(best[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
  fprintf(stderr,"[%.1fs it=%lld] E=%lld F=%.4f\n", now()-t0, iters, bestE, (double)N*N/(2.0*bestE));
}
static inline void record(void){ if(E<bestE){ bestE=E; memcpy(best,a,sizeof(a)); bestiter=iters; savebest(); } }

static int d[N], tabu[N];

int main(int argc,char**argv){
  int mode = argc>1?atoi(argv[1]):0;
  uint64_t seed = argc>2?strtoull(argv[2],0,10):1;
  double p1 = argc>3?atof(argv[3]):30.0;   // SA: T0 ; SAW: stall sweeps ; TS: tenure
  double p2 = argc>4?atof(argv[4]):0.5;    // SA: Tmin ; SAW: restart type ; TS: stall
  double alpha = argc>5?atof(argv[5]):0.995;
  double tlimit = argc>6?atof(argv[6]):10.0;
  out = argc>7?argv[7]:"/work/best.txt";
  t0=now(); rs=seed*2654435761u+12345u; if(!rs) rs=99; for(int i=0;i<64;i++) xr();
  long long runs=0;
  while(now()-t0<tlimit){
    for(int i=0;i<N;i++) a[i]=(xr()&1)?1:-1;
    initC(); record(); runs++;
    if(mode==0){ // SA
      double T=p1;
      while(T>p2){
        for(int s=0;s<N;s++){ int i=(int)(xr()%(uint64_t)N); int dd=deltaof(i);
          if(dd<=0||urand()<exp(-(double)dd/T)){ flip(i); E+=dd; if(E<bestE) record(); } }
        iters+=N; T*=alpha;
        if(now()-t0>tlimit) break;
      }
    } else if(mode==1){ // SAW: accept non-worsening, restart on stall
      long long stallmax=(long long)(p1*N); long long stall=0; long long base=0;
      while(1){
        int i=(int)(xr()%(uint64_t)N); int dd=deltaof(i);
        if(dd<=0){ flip(i); E+=dd; if(E<bestE){ record(); stall=0; } }
        else stall++;
        iters++;
        if(stall>stallmax) break;
        if((iters&1023)==0 && now()-t0>tlimit) break;
      }
    } else { // TS
      int tenure=(int)p1, stallmax=(int)p2;
      memset(tabu,0,sizeof(tabu));
      long long it=0, last=0;
      while(1){
        int bi=-1,bd=INT_MAX;
        for(int i=0;i<N;i++){ int dd=deltaof(i);
          if(tabu[i]<=it || E+dd<bestE){ if(dd<bd){bd=dd;bi=i;} } }
        if(bi<0) break;
        flip(bi); E+=bd; tabu[bi]=it+tenure; it++; iters++;
        if(E<bestE){ record(); last=it; }
        if(it-last>stallmax) break;
        if((it&255)==0 && now()-t0>tlimit) break;
      }
    }
  }
  fprintf(stderr,"mode=%d runs=%lld iters=%lld bestE=%lld F=%.4f time=%.1f\n",mode,runs,iters,bestE,(double)N*N/(2.0*bestE),now()-t0);
  return 0;
}
