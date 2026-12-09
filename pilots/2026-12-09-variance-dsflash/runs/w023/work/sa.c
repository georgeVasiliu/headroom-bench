#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>

#define N 650
static int x[N+1];
static short S[N+1][N+1];
static int L[N+1];
static int divs[N+1][32];
static int ndiv[N+1];

static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double rnd01(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }

static void build(void){
  for(int d=1;d<=N;d++){
    L[d]=N/d; int t=0;
    for(int m=1;m<=L[d];m++){ t+=x[m*d]; S[d][m]=(short)t; }
  }
}
static void builddiv(void){
  for(int i=1;i<=N;i++){ ndiv[i]=0; for(int d=1;d<=i;d++) if(i%d==0) divs[i][ndiv[i]++]=d; }
}
static long long calcE(void){
  long long e=0;
  for(int d=1;d<=N;d++) for(int m=1;m<=L[d];m++) e+=(long long)S[d][m]*S[d][m];
  return e;
}
static inline long long deltaflip(int i,int dx){
  long long de=0;
  for(int q=0;q<ndiv[i];q++){
    int d=divs[i][q];
    for(int k=i;k<=N;k+=d){ int t=S[d][k/d]; int u=t+dx; de += (long long)u*u-(long long)t*t; }
  }
  return de;
}
static inline void applyflip(int i,int dx){
  x[i]+=dx;
  for(int q=0;q<ndiv[i];q++){
    int d=divs[i][q];
    for(int k=i;k<=N;k+=d){ S[d][k/d]=(short)(S[d][k/d]+dx); }
  }
}

static long long bestE; static int bestx[N+1];

static void savebest(void){
  FILE*f=fopen("/work/best.txt","w");
  for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}

int main(int argc,char**argv){
  double timelimit = argc>1? atof(argv[1]) : 10.0;
  rs = argc>2? strtoull(argv[2],0,10) : 88172645463325252ULL;
  builddiv();
  bestE = (long long)1e18;
  clock_t start=clock();
  // initial random
  for(int i=1;i<=N;i++) x[i]= (rnd()&1)?1:-1;
  build();
  long long cur=calcE();
  if(cur<bestE){bestE=cur; memcpy(bestx,x,sizeof(x)); savebest();}
  fprintf(stderr,"init E=%lld\n",cur);

  int iters=0;
  while(1){
    double el = (double)(clock()-start)/CLOCKS_PER_SEC;
    if(el>timelimit) break;
    // SA run from current state
    double T0 = 300.0, Tmin=0.05;
    int steps = 200000;
    double T=T0;
    double cool = pow(Tmin/T0, 1.0/steps);
    for(int s=0;s<steps;s++){
      int i = 1 + (int)(rnd()%(unsigned)N);
      int dx = x[i]>0? -2: 2;
      long long de = deltaflip(i,dx);
      if(de<=0 || rnd01() < exp(-(double)de/T)){
        applyflip(i,dx); cur+=de;
        if(cur<bestE){ bestE=cur; memcpy(bestx,x,sizeof(x)); savebest(); fprintf(stderr,"best E=%lld t=%.1f\n",bestE,(double)(clock()-start)/CLOCKS_PER_SEC); }
      }
      T*=cool;
      iters++;
    }
    // recheck
    cur = calcE();
  }
  fprintf(stderr,"done best=%lld iters=%d\n",bestE,iters);
  return 0;
}
