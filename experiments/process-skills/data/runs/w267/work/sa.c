#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <time.h>
#include <string.h>
#define N 650
static int32_t A[N][N];
static int64_t g[N];
static int x[N], bestx[N];
static int64_t E, bestE;
static uint64_t rs;
static inline uint64_t rnd64(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double rnd01(){return (rnd64()>>11)*0x1.0p-53;}
static double now(){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
static void initx(int mode){
  int i;
  if(mode==0){ for(i=0;i<N;i++) x[i]=(rnd64()&1)?1:-1; }
  else if(mode==1){ for(i=0;i<N;i++) x[i]=((i&1)?-1:1); }
  else { for(i=0;i<N;i++) x[i]=(rnd64()&1)?1:-1; }
  int s=0; for(i=0;i<N;i++) s+=x[i];
  // balance roughly: if s>0 flip s/2 random +1s
  while(s>1){ int j=rnd64()%N; if(x[j]==1){x[j]=-1;s-=2;} }
  while(s<-1){ int j=rnd64()%N; if(x[j]==-1){x[j]=1;s+=2;} }
}
static void computeG(){
  int i,j; for(i=0;i<N;i++){ int64_t t=0; for(j=0;j<N;j++) t+=(int64_t)A[i][j]*x[j]; g[i]=t; }
  int64_t e=0; for(i=0;i<N;i++) e+=(int64_t)x[i]*g[i]; E=e;
}
static inline void flip(int i){
  int64_t xi=x[i];
  E += -4*xi*g[i];
  int j; const int32_t*row=A[i];
  for(j=0;j<N;j++) g[j]-=2*xi*row[j];
  x[i]=-xi;
}
static void save(const char*path){
  FILE*f=fopen(path,"w"); int i; for(i=0;i<N;i++) fputc(bestx[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
}
int main(int argc,char**argv){
  double tlimit = argc>1?atof(argv[1]):10.0;
  rs = argc>2?strtoull(argv[2],0,10):88172645463325252ULL;
  int mode = argc>3?atoi(argv[3]):0;
  int nruns = argc>4?atoi(argv[4]):1;
  FILE*f=fopen("A.bin","rb"); if(!f){printf("no A\n");return 1;}
  size_t got=fread(A,sizeof(int32_t),N*N,f); fclose(f); if(got!=(size_t)N*N){printf("bad read\n");return 1;}
  bestE=INT64_MAX;
  double t0=now();
  for(int run=0; run<nruns; run++){
    initx(mode); computeG();
    double T0=2000.0, T1=0.5;
    long steps = 3000000;
    double tend = t0 + tlimit*(run+1)/nruns;
    long s=0;
    while(1){
      double frac = (now()-t0)/tlimit; if(frac>1.0) frac=1.0;
      double T = T0*pow(T1/T0, frac);
      int i=rnd64()%N;
      int64_t delta=-4*(int64_t)x[i]*g[i];
      if(delta<=0 || rnd01() < exp(-(double)delta/T)) flip(i);
      if(E<bestE){bestE=E; memcpy(bestx,x,sizeof(x)); save("best_x.txt");}
      s++;
      if((s&0xFFFFF)==0 && now()>tend) break;
    }
    // greedy polish
    int improved=1;
    while(improved){ improved=0;
      for(int i=0;i<N;i++){ int64_t delta=-4*(int64_t)x[i]*g[i]; if(delta<0){flip(i); improved=1; if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(x));save("best_x.txt");}} }
    }
    fprintf(stderr,"run %d E=%lld best=%lld t=%.1f\n",run,(long long)E,(long long)bestE,now()-t0);
    if(now()>t0+tlimit) break;
  }
  printf("BEST %lld\n",(long long)bestE);
  save("best_x.txt");
  return 0;
}
