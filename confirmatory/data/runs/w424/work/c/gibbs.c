#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <limits.h>
#include <math.h>

#define N 178
#define PAD 177
#define TOT (N+2*PAD)
static int8_t b[TOT];
static int c[N];
static int E;
static uint64_t rs;
static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double rndd(void){ return (double)(rnd()>>11)*(1.0/9007199254740992.0); }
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
static int D[N]; static double W[N];
static void greedy(void){
  for(;;){
    int bd=0,bi=-1;
    for(int i=0;i<N;i++){ int d=deltaE(i); if(d<bd){bd=d;bi=i;} }
    if(bi<0) break; applyFlip(bi); E+=bd;
  }
}
int main(int argc,char**argv){
  unsigned long seed=argc>1?strtoul(argv[1],0,10):1;
  long budget=argc>2?atol(argv[2]):1000000;
  double T0=argc>3?atof(argv[3]):300;
  double Tf=argc>4?atof(argv[4]):5;
  int chunk=argc>5?atoi(argv[5]):100000;
  const char*start=argc>6?argv[6]:"";
  rs=seed*6364136223846793005ULL+1442695040888963407ULL; if(!rs)rs=1;
  memset(b,0,TOT); int8_t*x=b+PAD; int haveBest=0;
  if(start[0]){ FILE*f=fopen(start,"r"); if(f){ int i=0,ch; while((ch=fgetc(f))!=EOF&&i<N){ if(ch=='+'||ch=='-') x[i++]= ch=='+'?1:-1; } fclose(f); if(i==N){ computeE(); bestE=E; for(int i2=0;i2<N;i2++) bestA[i2]=x[i2]; haveBest=1; } } }
  long total=0; int run=0;
  while(total<budget){
    run++;
    if(run==1&&!haveBest){ for(int i=0;i<N;i++) x[i]=(rnd()&1)?1:-1; }
    else if(run>1){ for(int i=0;i<N;i++) x[i]=bestA[i]; int fl=4+rndn(10); for(int t=0;t<fl;t++) x[rndn(N)]*=-1; }
    computeE();
    long lim=budget-total; if(lim>chunk) lim=chunk;
    for(long t=0;t<lim;t++){
      double frac=(double)t/(double)lim;
      double T=T0*pow(Tf/T0,frac); if(T<0.05)T=0.05;
      int dmin=INT_MAX;
      for(int i=0;i<N;i++){ D[i]=deltaE(i); if(D[i]<dmin)dmin=D[i]; }
      double s=0;
      for(int i=0;i<N;i++){ W[i]=exp(-(double)(D[i]-dmin)/T); s+=W[i]; }
      double r=rndd()*s; int bi=0;
      for(int i=0;i<N;i++){ r-=W[i]; if(r<=0){bi=i;break;} }
      applyFlip(bi); E+=D[bi];
      if(E<bestE){ bestE=E; for(int i=0;i<N;i++) bestA[i]=x[i]; saveBest("/work/best.txt"); fprintf(stderr,"E=%d it=%ld run=%d\n",E,total+t,run); }
    }
    total+=lim;
    int pre=E; greedy();
    if(E<bestE){ bestE=E; for(int i=0;i<N;i++) bestA[i]=x[i]; saveBest("/work/best.txt"); fprintf(stderr,"E=%d (greedy) it=%ld\n",E,total); }
  }
  printf("BEST %d\n",bestE);
  return 0;
}
