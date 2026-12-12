#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static short W[N+1][N+1];
static int M[N+1];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double rnd01(){return (double)(rnd()>>11)*(1.0/9007199254740992.0);}
int x[N+1];
int h[N+1];
long long E;
int bx[N+1]; long long bE=1LL<<62;
double TLIMIT=30.0;
static double t0;
static double now(){return (double)clock()/CLOCKS_PER_SEC;}
static void computeE(){long long e=0;for(int d=1;d<=N;d++){int t=0;for(int i=d;i<=N;i+=d){t+=x[i];e+=(long long)t*t;}}E=e;}
static void computeH(){for(int k=1;k<=N;k++){int s=0;for(int j=1;j<=N;j++)s+=W[k][j]*x[j];h[k]=s-W[k][k]*x[k];}}
static void savebest(){ if(E<bE){bE=E; memcpy(bx,x,sizeof(x));
  FILE*f=fopen("best.txt","w");for(int i=1;i<=N;i++)fputc(x[i]>0?'+':'-',f);fputc('\n',f);fclose(f);
  printf("E=%lld\n",E); fflush(stdout);} }
static void polish(){ // greedy to local optimum
  int improved=1;
  while(improved){ improved=0;
    for(int k=1;k<=N;k++){ int d=-4*x[k]*h[k];
      if(d<0){ int xk=-x[k]; x[k]=xk; E+=d; for(int j=1;j<=N;j++) h[j]+=2*xk*W[k][j]; h[k]-=2*xk*W[k][k]; improved=1; } } }
}
static void sa(long long iters,double T0,double T1){
  double T=T0, cool=pow(T1/T0,1.0/(double)iters);
  for(long long it=0;it<iters;it++){
    int k=1+(int)(rnd()%(unsigned)N);
    int delta=-4*x[k]*h[k];
    if(delta<=0 || rnd01()<exp(-(double)delta/T)){
      int xk=-x[k]; x[k]=xk; E+=delta;
      for(int j=1;j<=N;j++) h[j]+=2*xk*W[k][j];
      h[k]-=2*xk*W[k][k];
    }
    T*=cool;
    if((it&1023)==0){ if(E<bE) savebest(); if(now()-t0>TLIMIT) return; }
  }
}
static double Eof(int *xx){int t;long long e=0;for(int d=1;d<=N;d++){t=0;for(int i=d;i<=N;i+=d){t+=xx[i];e+=(long long)t*t;}}return (double)e;}
int main(int argc,char**argv){
  t0=now();
  if(argc>1) TLIMIT=atof(argv[1]);
  for(int d=1;d<=N;d++)M[d]=N/d;
  for(int d=1;d<=N;d++){int m=M[d];for(int i=1;i<=m;i++)for(int j=1;j<=m;j++){int w=m-(i>j?i:j)+1;W[i*d][j*d]+=w;}}
  // alpha grid search
  double besta=0; long long bestE=1LL<<62; int tmp[N+1];
  for(int t=1;t<=100000;t++){
    double a=0.5*(double)t/100001.0;
    for(int n=1;n<=N;n++){ double v=a*n; v-=floor(v); tmp[n]= (v<0.5)?1:-1; }
    long long e=(long long)Eof(tmp);
    if(e<bestE){bestE=e;besta=a;memcpy(bx,tmp,sizeof(int)*(N+1));}
  }
  printf("alpha best %.8f E=%lld\n",besta,bestE);fflush(stdout);
  memcpy(x,bx,sizeof(x)); computeE(); computeH(); bE=1LL<<62; savebest();
  // multi-start SA
  double T0s[]={3000,1500,700,400};
  for(int round=0;round<4;round++){
    for(int rep=0;rep<3;rep++){
      if(rep==0) memcpy(x,bx,sizeof(x)); // start from best
      else { memcpy(x,bx,sizeof(x)); int nf=50+ (int)(rnd()%150); for(int i=0;i<nf;i++){int k=1+(int)(rnd()%N);x[k]=-x[k];} }
      computeE(); computeH(); if(E<bE) savebest();
      double T0=T0s[round];
      sa((long long)4000000,T0,0.4);
      polish(); if(E<bE) savebest();
      { long long chk=(long long)Eof(x); if(chk!=E){printf("DRIFT %lld vs %lld\n",E,chk); E=chk; computeH();} }
      if(now()-t0>TLIMIT) break;
    }
    if(now()-t0>TLIMIT) break;
  }
  printf("final best E=%lld  time=%.1f\n",bE,now()-t0);
  return 0;
}
