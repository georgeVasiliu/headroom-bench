#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>

#define N 650
static int x[N+1];
static int kd[N+1], off[N+1];
static int *ps;
static long long fd[N+1];
static int divs[N+1][80], ndiv[N+1];
static long long E;
static int bestx[N+1];
static long long bestE;

static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long rnd64(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double rndd(void){ return (rnd64()>>11)*(1.0/9007199254740992.0); }

void setup(void){
  int tot=0;
  for(int d=1; d<=N; d++){ kd[d]=N/d; off[d]=tot; tot+=kd[d]; }
  ps=malloc(sizeof(int)*tot);
  for(int p=1;p<=N;p++) ndiv[p]=0;
  for(int d=1; d<=N; d++) for(int p=d; p<=N; p+=d) divs[p][ndiv[p]++]=d;
}

void recompute_all(void){
  E=0;
  for(int d=1; d<=N; d++){
    int t=0,o=off[d]; long long f=0;
    for(int m=0;m<kd[d];m++){ t+=x[(m+1)*d]; ps[o+m]=t; f+=(long long)t*t; }
    fd[d]=f; E+=f;
  }
}

static inline long long flip(int p){
  int a=x[p], delta=-2*a; long long dE=0;
  int *dv=divs[p], nd=ndiv[p];
  for(int j=0;j<nd;j++){
    int d=dv[j]; int o=off[d]; int k=kd[d]; int m0=p/d-1;
    long long nf=0;
    int *q=ps+o;
    for(int m=0;m<m0;m++){ long long v=q[m]; nf+=v*v; }
    for(int m=m0;m<k;m++){ int v=q[m]+delta; q[m]=v; nf+=(long long)v*v; }
    dE+=nf-fd[d]; fd[d]=nf;
  }
  x[p]=-a; E+=dE; return dE;
}

void save_best(const char *path){
  FILE *f=fopen(path,"w");
  for(int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}

int main(int argc,char**argv){
  long long seed = argc>1?atoll(argv[1]):12345;
  double tlimit = argc>2?atof(argv[2]):10.0;
  rs ^= (unsigned long long)seed*0x9E3779B97F4A7C15ULL;
  setup();
  for(int i=0;i<200;i++) rnd64();
  bestE = (long long)1<<62;
  clock_t t0=clock();
  long long iters=0;
  int restart=0;
  while(1){
    double el = (double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>tlimit) break;
    // random init
    for(int i=1;i<=N;i++) x[i] = (rnd64()&1)?1:-1;
    recompute_all();
    restart++;
    double T = 3.0;
    int stall=0; long long lastE=E;
    while(1){
      // one sweep of SA
      for(int s=0;s<N;s++){
        int p = 1 + (int)(rnd64()%N);
        long long dE = flip(p);
        if(dE>0){
          double pr = exp(-(double)dE/T);
          if(rndd()>=pr) flip(p); // revert
        }
        iters++;
      }
      if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); save_best("/work/best.txt"); }
      T *= 0.99;
      if(T<0.35) T=0.35;
      if(E<lastE){ lastE=E; stall=0; } else stall++;
      if(stall>400) break;
      el = (double)(clock()-t0)/CLOCKS_PER_SEC;
      if(el>tlimit) break;
    }
    // greedy descent to local optimum
    int improved=1;
    while(improved){
      improved=0;
      for(int p=1;p<=N;p++){
        long long dE=flip(p);
        if(dE<0){ improved=1; }
        else flip(p);
      }
      if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); save_best("/work/best.txt"); }
    }
    if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); save_best("/work/best.txt"); }
    fprintf(stderr,"restart %d E=%lld best=%lld t=%.1f\n",restart,E,bestE,el);
  }
  printf("BEST %lld iters %lld restarts %d\n",bestE,iters,restart);
  return 0;
}
