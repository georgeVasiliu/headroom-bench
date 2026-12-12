#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>

#define N 650
static int A[N][N];
static long long D;
static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int m){ return (int)(rnd()%(unsigned long long)m); }
static inline double rndd(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }

static int x[N]; static long long h[N]; static long long E;
static int best[N]; static long long bestE = (1LL<<62);

static long long energyDirect(const int *y){
  long long E=0;
  for(int d=1;d<=N;d++){ long long t=0; for(int i=d;i<=N;i+=d){ t+=y[i-1]; E+=t*t; } }
  return E;
}
static void computeAll(void){
  long long s=0;
  for(int i=0;i<N;i++){ long long q=0; for(int j=0;j<N;j++) q+=(long long)A[i][j]*x[j]; h[i]=q; s+=q*x[i]; }
  E=D+s;
}
static inline void flip(int k){
  long long xk=x[k];
  E += -4*xk*h[k];
  x[k]=-xk;
  for(int i=0;i<N;i++) h[i]-= 2*xk*A[i][k];
  h[k]=-h[k];
}
static int order[N];
static void descent(void){
  for(int i=0;i<N;i++) order[i]=i;
  int changed=1;
  while(changed){
    changed=0;
    for(int i=N-1;i>0;i--){ int j=rndint(i+1); int t=order[i]; order[i]=order[j]; order[j]=t; }
    for(int t=0;t<N;t++){ int k=order[t]; if(x[k]*h[k]>0){ flip(k); changed=1; } }
  }
}
static void sa(double t0,double t1,int iters){
  double T=t0;
  for(int it=0;it<iters;it++){
    T = t0*pow(t1/t0,(double)it/iters);
    int k=rndint(N);
    long long dE=-4*x[k]*h[k];
    if(dE<=0 || rndd()<exp(-(double)dE/T)){ flip(k); if(E<bestE){bestE=E; memcpy(best,x,sizeof(x));} }
  }
}
static void saveBest(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<N;i++) fputc(x[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static void loadBest(const char*fn){
  FILE*f=fopen(fn,"r"); if(!f) return;
  int c,i=0; while((c=fgetc(f))!=EOF && i<N){ if(c=='+'){x[i++]=1;} else if(c=='-'){x[i++]=-1;} }
  fclose(f);
  if(i==N){ computeAll(); if(E<bestE){bestE=E; memcpy(best,x,sizeof(x));} }
}
int main(int argc,char**argv){
  double timelimit = argc>1?atof(argv[1]):10.0;
  rs ^= (unsigned long long)(argc>2?atoll(argv[2]):1)*2654435761ULL+12345ULL;
  for(int i=0;i<40;i++) rnd();
  /* build A */
  for(int d=1;d<=N;d++){
    for(int i=d;i<=N;i+=d) for(int j=d;j<=N;j+=d){
      int m = i>j?i:j;
      A[i-1][j-1] += N/d + 1 - m/d;
    }
  }
  for(int i=0;i<N;i++){ D+=A[i][i]; A[i][i]=0; }
  loadBest("best.txt");
  clock_t t0=clock();
  int iter=0;
  int startmode = argc>3?atoi(argv[3]):0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < timelimit){
    iter++;
    if(startmode==1 && bestE<(1LL<<60)) memcpy(x,best,sizeof(x));
    else for(int i=0;i<N;i++) x[i]= (rnd()&1)?1:-1;
    startmode=0;
    computeAll();
    descent();
    if(E<bestE){ bestE=E; memcpy(best,x,sizeof(x)); saveBest("best.txt"); fprintf(stderr,"iter %d best %lld\n",iter,bestE); }
    /* perturb loop */
    for(int r=0;r<60;r++){
      int q = 2+rndint(18);
      for(int t=0;t<q;t++) flip(rndint(N));
      descent();
      if(E<bestE){ bestE=E; memcpy(best,x,sizeof(x)); saveBest("best.txt"); fprintf(stderr,"iter %d.%d best %lld\n",iter,r,bestE);}
      else { memcpy(x,best,sizeof(x)); computeAll(); }
    }
  }
  /* final SA refinement from best */
  memcpy(x,best,sizeof(x)); computeAll();
  for(int round=0;round<6;round++){
    sa(60.0/(round+1),0.05,400000);
    descent();
    if(E<bestE){ bestE=E; memcpy(best,x,sizeof(x)); saveBest("best.txt"); fprintf(stderr,"SA best %lld\n",bestE);}
    else { memcpy(x,best,sizeof(x)); computeAll(); }
  }
  fprintf(stderr,"DONE best %lld check %lld\n",bestE,energyDirect(best));
  saveBest("best.txt");
  return 0;
}
