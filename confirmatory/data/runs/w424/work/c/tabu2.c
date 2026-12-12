#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <limits.h>

#define N 178
#define PAD 177
#define TOT (N+2*PAD)
static int8_t b[TOT];
static int c[N];
static int E;
static int tabu[N];
static int iter=0;

static uint64_t rs;
static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndn(int n){ return (int)(rnd()%(uint64_t)n); }

static void computeE(void){
  E=0; const int8_t*x=b+PAD;
  for(int k=1;k<N;k++){ int s=0; for(int i=0;i+k<N;i++) s+=x[i]*x[i+k]; c[k]=s; E+=s*s; }
}
static inline int deltaE(int i){
  int ai=b[PAD+i]; int d=0; const int8_t*p=b+PAD+i;
  for(int k=1;k<N;k++){ int dk=-2*ai*(p[k]+p[-k]); d+=dk*((c[k]<<1)+dk); }
  return d;
}
static inline void applyFlip(int i){
  int ai=b[PAD+i]; const int8_t*p=b+PAD+i;
  for(int k=1;k<N;k++) c[k]+=-2*ai*(p[k]+p[-k]);
  b[PAD+i]=-ai;
}
static int bestA[N]; static int bestE=INT_MAX;
static void saveBest(const char*path){
  FILE*f=fopen(path,"w");
  for(int i=0;i<N;i++) fputc(bestA[i]>0?'+':'-',f);
  fputc('\n',f); fprintf(f,"%d\n",bestE); fclose(f);
}
int main(int argc,char**argv){
  unsigned long seed=argc>1?strtoul(argv[1],0,10):1;
  long budget=argc>2?atol(argv[2]):1000000;
  int tmin=argc>3?atoi(argv[3]):8;
  int tmax=argc>4?atoi(argv[4]):18;
  int chunk=argc>5?atoi(argv[5]):20000;
  int cand=argc>6?atoi(argv[6]):0;   /* 0 = full scan, else candidate list size */
  rs=seed*6364136223846793005ULL+1442695040888963407ULL; if(!rs)rs=1;
  memset(b,0,TOT);
  int8_t*x=b+PAD;
  long total=0; int run=0;
  while(total<budget){
    run++;
    if(run%5!=0||bestE==INT_MAX){ for(int i=0;i<N;i++) x[i]=(rnd()&1)?1:-1; }
    else { for(int i=0;i<N;i++) x[i]=bestA[i]; int fl=4+rndn(10); for(int t=0;t<fl;t++) x[rndn(N)]*=-1; }
    computeE();
    memset(tabu,0,sizeof(tabu));
    long lim=budget-total; if(lim>chunk) lim=chunk;
    for(long t=0;t<lim;t++){
      iter++;
      int bd=INT_MAX; int bi=-1;
      if(cand==0){
        for(int i=0;i<N;i++){ if(tabu[i]>iter) continue; int d=deltaE(i); if(d<bd){bd=d;bi=i;} }
      } else {
        for(int q=0;q<cand;q++){ int i=rndn(N); if(tabu[i]>iter) continue; int d=deltaE(i); if(d<bd){bd=d;bi=i;} }
      }
      if(bi<0){ memset(tabu,0,sizeof(tabu)); continue; }
      applyFlip(bi); E+=bd;
      tabu[bi]=iter+tmin+rndn(tmax-tmin+1);
      if(E<bestE){ bestE=E; for(int i=0;i<N;i++) bestA[i]=x[i]; saveBest("/work/best.txt");
        fprintf(stderr,"E=%d iter=%d run=%d\n",E,iter,run); }
    }
    total+=lim;
  }
  printf("BEST %d\n",bestE);
  return 0;
}
