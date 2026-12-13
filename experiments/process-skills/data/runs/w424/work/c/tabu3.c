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
static void tabuRun(long lim,int tmin,int tmax){
  memset(tabu,0,sizeof(tabu));
  for(long t=0;t<lim;t++){
    iter++;
    int bd=INT_MAX; int bi=-1;
    for(int i=0;i<N;i++){ if(tabu[i]>iter) continue; int d=deltaE(i); if(d<bd){bd=d;bi=i;} }
    if(bi<0){ memset(tabu,0,sizeof(tabu)); continue; }
    applyFlip(bi); E+=bd;
    tabu[bi]=iter+tmin+rndn(tmax-tmin+1);
    if(E<bestE){ bestE=E; for(int i=0;i<N;i++) bestA[i]=b[PAD+i]; saveBest("/work/best.txt");
      fprintf(stderr,"E=%d iter=%d\n",E,iter); }
  }
}
int main(int argc,char**argv){
  unsigned long seed=argc>1?strtoul(argv[1],0,10):1;
  long budget=argc>2?atol(argv[2]):1000000;
  int tmin=argc>3?atoi(argv[3]):4;
  int tmax=argc>4?atoi(argv[4]):10;
  int chunk=argc>5?atoi(argv[5]):20000;
  int kickmin=argc>6?atoi(argv[6]):4;
  int kickmax=argc>7?atoi(argv[7]):14;
  const char*start=argc>8?argv[8]:"";
  rs=seed*6364136223846793005ULL+1442695040888963407ULL; if(!rs)rs=1;
  memset(b,0,TOT);
  int8_t*x=b+PAD;
  int haveBest=0;
  if(start[0]){
    FILE*f=fopen(start,"r"); if(f){ int i=0,ch; while((ch=fgetc(f))!=EOF&&i<N){ if(ch=='+'||ch=='-'){ x[i++]= ch=='+'?1:-1; } } fclose(f);
      if(i==N){ computeE(); bestE=E; for(int i=0;i<N;i++) bestA[i]=x[i]; haveBest=1; fprintf(stderr,"start E=%d\n",E);} }
  }
  long total=0; int run=0;
  while(total<budget){
    run++;
    if(!haveBest || run==1){ /* keep current */ }
    if(run==1 && !haveBest){ for(int i=0;i<N;i++) x[i]=(rnd()&1)?1:-1; }
    else if(run>1){ for(int i=0;i<N;i++) x[i]=bestA[i]; int fl=kickmin+rndn(kickmax-kickmin+1); for(int t=0;t<fl;t++) x[rndn(N)]*=-1; }
    computeE();
    long lim=budget-total; if(lim>chunk) lim=chunk;
    tabuRun(lim,tmin,tmax);
    total+=lim; haveBest=1;
  }
  printf("BEST %d\n",bestE);
  return 0;
}
