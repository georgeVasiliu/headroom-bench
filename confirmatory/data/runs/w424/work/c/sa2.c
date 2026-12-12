#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <limits.h>

#define N 178
#define PAD 177
#define TOT (N+2*PAD)
static int8_t b[TOT];        /* padded sequence, zeros outside [PAD, PAD+N-1] */
static int c[N];
static long E;

static uint64_t rs;
static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double rndd(void){ return (double)(rnd()>>11)*(1.0/9007199254740992.0); }

static void computeE(void){
  E=0;
  for(int k=1;k<N;k++){ int s=0; const int8_t*x=b+PAD; for(int i=0;i+k<N;i++) s+=x[i]*x[i+k]; c[k]=s; E+=(long)s*s; }
}
/* single pass: compute dk into tmp, return delta */
static int16_t tmp[N];
static inline long deltaE(int i){
  int ai=b[PAD+i]; long d=0; const int8_t*p=b+PAD+i;
  for(int k=1;k<N;k++){
    int dk=-2*ai*(p[k]+p[-k]);
    tmp[k]=dk;
    d += (long)dk*((c[k]<<1)+dk);
  }
  return d;
}
static inline void applyDelta(int i){
  int ai=b[PAD+i];
  for(int k=1;k<N;k++) c[k]+=tmp[k];
  b[PAD+i]=-ai;
}
static int bestA[N]; static long bestE=LONG_MAX;
static void saveBest(const char*path){
  FILE*f=fopen(path,"w");
  for(int i=0;i<N;i++) fputc(bestA[i]>0?'+':'-',f);
  fputc('\n',f); fprintf(f,"%ld\n",bestE); fclose(f);
}
static void greedy(void){
  for(;;){
    long bd=0; int bi=-1;
    for(int i=0;i<N;i++){ long d=deltaE(i); if(d<bd){bd=d;bi=i;} }
    if(bi<0) break;
    deltaE(bi); applyDelta(bi); E+=bd;
  }
}
static double curT=1.0;
static double probs[2048];
static void setT(double T){ curT=T; for(int d=1;d<2048;d++) probs[d]=exp(-(double)d/T); }

int main(int argc,char**argv){
  unsigned long seed = argc>1?strtoul(argv[1],0,10):12345;
  rs = seed*6364136223846793005ULL + 1442695040888963407ULL; if(!rs) rs=1;
  long budget = argc>2?atol(argv[2]):40000000;
  double T0 = argc>3?atof(argv[3]):20.0;
  double Tf = argc>4?atof(argv[4]):0.5;
  long chunk = argc>5?atol(argv[5]):2000000;
  memset(b,0,TOT);
  long total=0; int run=0;
  setT(T0);
  while(total<budget){
    run++;
    int8_t*x=b+PAD;
    if(run%4!=0 || bestE==LONG_MAX){
      for(int i=0;i<N;i++) x[i]=(rnd()&1)?1:-1;
    } else {
      for(int i=0;i<N;i++) x[i]=bestA[i];
      int fl = 3 + (int)(rnd()%10);
      for(int t=0;t<fl;t++) x[rnd()%N]*=-1;
    }
    computeE();
    long steps = budget-total; if(steps>chunk) steps=chunk;
    for(long t=0;t<steps;t++){
      if((t&127)==0){
        double frac=(double)t/(double)steps;
        double T=T0*pow(Tf/T0,frac); if(T<1e-6)T=1e-6; setT(T);
      }
      int i=(int)(rnd()%N);
      long d=deltaE(i);
      int acc;
      if(d<=0) acc=1;
      else if(d>=2047) acc=0;
      else acc = (rndd()<probs[d]);
      if(acc){ applyDelta(i); E+=d; }
    }
    total+=steps;
    greedy();
    if(E<bestE){ bestE=E; for(int i=0;i<N;i++) bestA[i]=x[i]; saveBest("/work/best.txt");
      fprintf(stderr,"run %d E=%ld (total %ld)\n",run,E,total); }
  }
  printf("BEST %ld\n",bestE);
  return 0;
}
