#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <limits.h>

#define N 178
static int8_t a[N];
static int c[N];
static long E;
static double curT=1.0;

static uint64_t rs;
static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double rndd(void){ return (double)(rnd()>>11)*(1.0/9007199254740992.0); }

static void computeE(void){
  E=0;
  for(int k=1;k<N;k++){ int s=0; for(int i=0;i+k<N;i++) s+=a[i]*a[i+k]; c[k]=s; E+=(long)s*s; }
}

/* compute delta of flipping i without applying */
static inline long deltaE(int i){
  int ai=a[i]; long d=0;
  for(int k=1;k<N;k++){
    int v=0;
    if(i+k<N) v+=a[i+k];
    if(i-k>=0) v+=a[i-k];
    int dk=-2*ai*v;
    d += (long)dk*((c[k]<<1)+dk);
  }
  return d;
}
static inline void applyFlip(int i){
  int ai=a[i];
  for(int k=1;k<N;k++){
    int v=0;
    if(i+k<N) v+=a[i+k];
    if(i-k>=0) v+=a[i-k];
    c[k] += -2*ai*v;
  }
  a[i]=-ai;
}

static int bestA[N]; static long bestE;
static void saveBest(const char*path){
  FILE*f=fopen(path,"w");
  for(int i=0;i<N;i++) fputc(bestA[i]>0?'+':'-',f);
  fputc('\n',f);
  fprintf(f,"%ld\n",bestE);
  fclose(f);
}

static void greedy(void){
  for(;;){
    long bd=0; int bi=-1;
    for(int i=0;i<N;i++){ long d=deltaE(i); if(d<bd){bd=d;bi=i;} }
    if(bi<0) break;
    applyFlip(bi); E+=bd;
  }
}


int main(int argc,char**argv){
  unsigned long seed = argc>1?strtoul(argv[1],0,10):12345;
  rs = seed*6364136223846793005ULL + 1442695040888963407ULL; if(!rs) rs=1;
  long budget = argc>2?atol(argv[2]):40000000;
  double T0 = argc>3?atof(argv[3]):20.0;
  double Tf = argc>4?atof(argv[4]):0.5;
  bestE=LONG_MAX;
  long total=0; int run=0;
  while(total<budget){
    run++;
    if(run%3!=0 || bestE==LONG_MAX){
      for(int i=0;i<N;i++) a[i]= (rnd()&1)?1:-1;
    } else {
      memcpy(a,bestA,N);
      int fl = 4 + (int)(rnd()%12);
      for(int t=0;t<fl;t++) a[rnd()%N]*=-1;
    }
    computeE();
    long steps = budget-total; if(steps>2000000) steps=2000000;
    for(long t=0;t<steps;t++){
      if((t&255)==0){
        double frac=(double)t/(double)steps;
        double T=T0*pow(Tf/T0,frac);
        if(T<1e-9)T=1e-9;
        /* store in static */
        extern double curT; curT=T;
      }
      int i=(int)(rnd()%N);
      long d=deltaE(i);
      if(d<=0 || rndd()<exp(-(double)d/curT)){
        applyFlip(i); E+=d;
      }
    }
    total+=steps;
    greedy();
    if(E<bestE){ bestE=E; memcpy(bestA,a,N); saveBest("/work/best.txt");
      fprintf(stderr,"run %d E=%ld  (total %ld)\n",run,E,total); }
  }
  printf("BEST %ld\n",bestE);
  return 0;
}
