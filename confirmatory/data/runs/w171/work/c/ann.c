#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650
static int k_[N+2], off[N+3], Qjj[N+2];
static int ndiv[N+2]; static int divs[N+2][32];
static short S[4400];
static int T[4400];
static signed char x[N+2];
static int E;
static int bestE; 

static unsigned long long rngs;
static inline unsigned long long xr(){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return rngs; }
static inline int rnd(int n){ return (int)(xr()%(unsigned)n); }

static void build(){
  int d,j;
  off[1]=0;
  for(d=1;d<=N;d++){ k_[d]=N/d; off[d+1]=off[d]+k_[d]; }
  for(d=1;d<=N;d++) for(int m=1;m<=k_[d];m++){ int p=d*m; Qjj[p]++; }
  for(j=1;j<=N;j++){ ndiv[j]=0; for(d=1;d<=j;d++) if(j%d==0) divs[j][ndiv[j]++]=d; }
}
static void compute(){
  int d,m;
  E=0;
  for(d=1;d<=N;d++){
    int t=0,base=off[d];
    for(m=1;m<=k_[d];m++){ t+=x[d*m]; S[base+m-1]=t; E+=t*t; }
    for(m=k_[d];m>=1;m--){ T[base+m-1]=t; t-=S[base+m-1]; }
  }
}
static inline int Gj(int j){
  int s=0, nd=ndiv[j];
  for(int q=0;q<nd;q++){ int d=divs[j][q]; s += T[off[d]+j/d-1]; }
  return s;
}
static inline int delta(int j){ return 4*Qjj[j]-4*(int)x[j]*Gj(j); }
static inline void doflip(int j){
  int xo=x[j]; int tw=-2*xo;
  E += 4*Qjj[j] - 4*xo*Gj(j);
  int nd=ndiv[j];
  for(int q=0;q<nd;q++){
    int d=divs[j][q]; int lo=j/d; int base=off[d]; int kd=k_[d];
    for(int m=lo;m<=kd;m++) S[base+m-1]+=tw;
    int t=0;
    for(int m=kd;m>=1;m--){ t+=S[base+m-1]; T[base+m-1]=t; }
  }
  x[j]=-xo;
}
static void savebest(const char*path){
  bestE=E;
  FILE*f=fopen(path,"w");
  for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static void greedy_descent(){
  int improved=1;
  while(improved){
    improved=0;
    int bj=-1,bd=0;
    for(int j=1;j<=N;j++){ int d=delta(j); if(d<bd){bd=d;bj=j;} }
    if(bj>0){ doflip(bj); improved=1; }
  }
}

int main(int argc,char**argv){
  double seconds = argc>1?atof(argv[1]):10.0;
  rngs = argc>2?strtoull(argv[2],0,10):88172645463325252ULL;
  const char*out = argc>3?argv[3]:"best.txt";
  double T0 = argc>4?atof(argv[4]):300.0;
  double T1 = argc>5?atof(argv[5]):0.7;
  clock_t t0=clock();
  build();
  bestE=1<<30;
  long long iters=0, acc=0;
  int restart=0;
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>seconds) break;
    restart++;
    for(int i=1;i<=N;i++) x[i] = (xr()&1)?1:-1;
    compute();
    if(E<bestE) savebest(out);
    long long steps = 200000;
    for(long long s=0;s<steps;s++){
      double frac=(double)s/steps;
      double Tt = T0*pow(T1/T0,frac);
      int j=1+rnd(N);
      int d=delta(j);
      iters++;
      if(d<=0 || (double)(xr()>>11)/9007199254740992.0 < exp(-(double)d/Tt)){ doflip(j); acc++; }
      if((s&2047)==0 && E<bestE) savebest(out);
    }
    greedy_descent();
    if(E<bestE) savebest(out);
    if((restart&15)==0){
      double el2=(double)(clock()-t0)/CLOCKS_PER_SEC;
      fprintf(stderr,"r=%d best=%d cur=%d iters=%lld acc=%lld t=%.1f\n",restart,bestE,E,iters,acc,el2);
    }
  }
  fprintf(stderr,"FINAL best=%d iters=%lld acc=%lld restarts=%d\n",bestE,iters,acc,restart);
  return 0;
}
