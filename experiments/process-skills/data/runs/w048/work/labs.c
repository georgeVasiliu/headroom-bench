#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define MAXN 512
static int N;
static signed char a[MAXN];
static int C[MAXN];
static long long E;
static int tabu[MAXN];
static signed char bestA[MAXN];
static long long bestE;
static uint64_t rs;
static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }

static void initFromArray(const signed char* src){
  memcpy(a,src,N);
  for(int k=1;k<N;k++){int s=0;for(int i=0;i+k<N;i++) s+=a[i]*a[i+k]; C[k]=s;}
  E=0; for(int k=1;k<N;k++) E+=(long long)C[k]*C[k];
}

static inline int deltaE(int p){
  int ap=a[p]; int d=0; int kmax=N-1;
  int m = p < kmax-p ? p : kmax-p;
  int K = kmax - m;
  for(int k=1;k<=m;k++){ int t=a[p+k]+a[p-k]; d += 4*t*(t-ap*C[k]); }
  if(p > m){
    for(int k=m+1;k<=K;k++){ int t=a[p-k]; d += 4*t*(t-ap*C[k]); }
  } else {
    for(int k=m+1;k<=K;k++){ int t=a[p+k]; d += 4*t*(t-ap*C[k]); }
  }
  return d;
}

static inline void doflip(int p, int d){
  int ap=a[p]; int kmax=N-1;
  int m = p < kmax-p ? p : kmax-p;
  int K = kmax - m;
  for(int k=1;k<=m;k++){ int t=a[p+k]+a[p-k]; C[k] -= 2*ap*t; }
  if(p > m){
    for(int k=m+1;k<=K;k++){ int t=a[p-k]; C[k] -= 2*ap*t; }
  } else {
    for(int k=m+1;k<=K;k++){ int t=a[p+k]; C[k] -= 2*ap*t; }
  }
  a[p]=-ap; E+=d;
}

static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

static void saveBest(const char*out){
  FILE*f=fopen(out,"w");
  if(!f) return;
  for(int i=0;i<N;i++) fputc(bestA[i]>0?'+':'-',f);
  fputc('\n',f);
  fclose(f);
}

int main(int argc,char**argv){
  if(argc<8){ fprintf(stderr,"usage: n seed tlim T stag mode out\n"); return 1; }
  N=atoi(argv[1]); rs=(uint64_t)strtoull(argv[2],0,10); double tlim=atof(argv[3]);
  int T=atoi(argv[4]); int stag=atoi(argv[5]); int mode=atoi(argv[6]); const char*out=argv[7];
  double t0=now();
  bestE = 1LL<<60;
  int dl[MAXN];
  long long iters=0;
  int restart=0;
  while(now()-t0 < tlim){
    restart++;
    if(mode==0 || restart==1){
      for(int i=0;i<N;i++) a[i] = (rnd()&1)?1:-1;
    } else {
      // perturb global best
      memcpy(a,bestA,N);
      int fl = 1 + (int)(rnd()% (N/4));
      for(int j=0;j<fl;j++){ int p=(int)(rnd()%N); a[p]=-a[p]; }
    }
    initFromArray(a);
    for(int i=0;i<N;i++) tabu[i]=0;
    long long locbest = E;
    long long lastimp = 0;
    long long it=0;
    while(1){
      it++; iters++;
      int bestp=-1, bestd=0;
      int bi=-1; int bd2=0;
      for(int p=0;p<N;p++){
        int d = deltaE(p);
        dl[p]=d;
        if(tabu[p] > it) {
          if(E + d < bestE){ if(bestp<0 || d<bestd){ bestp=p; bestd=d; } }
        } else {
          if(bestp<0 || d<bestd){ bestp=p; bestd=d; }
        }
      }
      if(bestp<0) bestp=0, bestd=dl[0];
      doflip(bestp,bestd);
      tabu[bestp] = (int)it + T + (int)(rnd()%T);
      if(E < bestE){ bestE=E; memcpy(bestA,a,N); saveBest(out); }
      if(E < locbest){ locbest=E; lastimp=it; }
      if(it - lastimp > stag) break;
      if((iters & 0xFFFFF)==0 && now()-t0>=tlim) break;
    }
    if((restart&7)==0){
      fprintf(stderr,"restart %d iters %lld bestE %lld elapsed %.1f\n",restart,iters,bestE,now()-t0);
    }
  }
  fprintf(stderr,"done iters %lld bestE %lld\n",iters,bestE);
  return 0;
}
