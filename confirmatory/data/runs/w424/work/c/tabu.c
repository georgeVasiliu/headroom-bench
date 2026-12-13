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
static long E;
static int tabu[N];
static long iter=0;

static uint64_t rs;
static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndn(int n){ return (int)(rnd()%(uint64_t)n); }

static void computeE(void){
  E=0; const int8_t*x=b+PAD;
  for(int k=1;k<N;k++){ int s=0; for(int i=0;i+k<N;i++) s+=x[i]*x[i+k]; c[k]=s; E+=(long)s*s; }
}
static inline long deltaE(int i){
  int ai=b[PAD+i]; long d=0; const int8_t*p=b+PAD+i;
  for(int k=1;k<N;k++){ int dk=-2*ai*(p[k]+p[-k]); d+=(long)dk*((c[k]<<1)+dk); }
  return d;
}
static inline void applyFlip(int i){
  int ai=b[PAD+i]; const int8_t*p=b+PAD+i;
  for(int k=1;k<N;k++) c[k]+=-2*ai*(p[k]+p[-k]);
  b[PAD+i]=-ai;
}
static int bestA[N]; static long bestE=LONG_MAX;
static void saveBest(const char*path){
  FILE*f=fopen(path,"w");
  for(int i=0;i<N;i++) fputc(bestA[i]>0?'+':'-',f);
  fputc('\n',f); fprintf(f,"%ld\n",bestE); fclose(f);
}
int main(int argc,char**argv){
  unsigned long seed=argc>1?strtoul(argv[1],0,10):1;
  long budget=argc>2?atol(argv[2]):1000000;
  int tmin=argc>3?atoi(argv[3]):8;
  int tmax=argc>4?atoi(argv[4]):18;
  int chunk=argc>5?atoi(argv[5]):20000;
  rs=seed*6364136223846793005ULL+1442695040888963407ULL; if(!rs)rs=1;
  memset(b,0,TOT);
  int8_t*x=b+PAD;
  long total=0; int run=0;
  while(total<budget){
    run++;
    if(run%5!=0||bestE==LONG_MAX){ for(int i=0;i<N;i++) x[i]=(rnd()&1)?1:-1; }
    else { for(int i=0;i<N;i++) x[i]=bestA[i]; int fl=4+rndn(10); for(int t=0;t<fl;t++) x[rndn(N)]*=-1; }
    computeE();
    memset(tabu,0,sizeof(tabu));
    long lim=budget-total; if(lim>chunk) lim=chunk;
    long start=iter;
    for(long t=0;t<lim;t++){
      iter++;
      long bd=LONG_MAX; int bi=-1;
      for(int i=0;i<N;i++){
        if(tabu[i]>iter) continue;
        long d=deltaE(i);
        if(d<bd){bd=d;bi=i;}
      }
      if(bi<0){ memset(tabu,0,sizeof(tabu)); continue; }
      applyFlip(bi); E+=bd;
      tabu[bi]=iter+tmin+rndn(tmax-tmin+1);
      if(E<bestE){ bestE=E; for(int i=0;i<N;i++) bestA[i]=x[i]; saveBest("/work/best.txt");
        fprintf(stderr,"E=%ld iter=%ld run=%d\n",E,iter,run); }
    }
    total+=lim;
  }
  printf("BEST %ld\n",bestE);
  return 0;
}
