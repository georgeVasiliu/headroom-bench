#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <math.h>
#define N 650
#ifndef STAG
#define STAG 3000
#endif
static int A[N+1][N+1];
static int x[N+1], y[N+1], Ld[N+1];
static long long E, bestE;
static int bestx[N+1];
static unsigned long long rs;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static inline int rndint(int n){ return (int)(rnd()%(unsigned long long)n); }
static inline double rndd(){ return (rnd()>>11)*(1.0/9007199254740992.0); }
static void buildA(){
  for(int d=1;d<=N;d++) Ld[d]=N/d;
  memset(A,0,sizeof(A));
  for(int d=1;d<=N;d++){int L=Ld[d];
    for(int k1=1;k1<=L;k1++){int i=k1*d;
      for(int k2=1;k2<=L;k2++){int j=k2*d;
        A[i][j]+= L-((k1>k2)?k1:k2)+1;}}}
}
static void computeY(){for(int i=1;i<=N;i++){long long s=0;for(int j=1;j<=N;j++)s+=(long long)A[i][j]*x[j];y[i]=(int)s;}}
static long long computeE(){long long e=0;for(int i=1;i<=N;i++)e+=(long long)x[i]*y[i];return e;}
static void savebest(const char*path){
  FILE*f=fopen(path,"w"); for(int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
}
static inline void flip(int j){
  int xj=x[j]; int dE=4*(A[j][j]-x[j]*y[j]);
  x[j]=-xj; for(int i=1;i<=N;i++) y[i]+= -2*xj*A[i][j]; E+=dE;
}
int main(int argc,char**argv){
  long long seed = argc>1?atoll(argv[1]):1;
  long long iters = argc>2?atoll(argv[2]):20000000;
  int mode = argc>3?atoi(argv[3]):0;
  int par = argc>4?atoi(argv[4]):12;
  const char*out = argc>5?argv[5]:"o.txt";
  const char*init = argc>6?argv[6]:"rand";
  rs = seed*2654435761ULL + 88172645463325252ULL; if(!rs) rs=1;
  for(int i=0;i<10;i++) rnd();
  buildA();
  if(strcmp(init,"rand")==0){ for(int i=1;i<=N;i++) x[i]= rnd()&1?1:-1; }
  else { FILE*f=fopen(init,"r"); int c,i=1; while((c=fgetc(f))!=EOF && i<=N){ if(c=='+')x[i++]=1; else if(c=='-')x[i++]=-1;} fclose(f); while(i<=N) x[i++]=1; }
  computeY(); E=computeE(); bestE=E; memcpy(bestx,x,sizeof(x));
  if(mode==0){ // tabu + ILS + 2opt on stagnation
    int *tabu=calloc(N+1,sizeof(int)); long long lastimp=0;
    for(long long it=0; it<iters; it++){
      int bestj=-1,bestdE=INT_MAX;
      for(int j=1;j<=N;j++){ int dE=4*(A[j][j]-x[j]*y[j]);
        if(tabu[j]>it && !(E+dE<bestE)) continue;
        if(dE<bestdE){bestdE=dE;bestj=j;} }
      if(bestj<0){bestj=1+rndint(N);}
      flip(bestj); tabu[bestj]=(int)(it+par+rndint(par+1));
      if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(x));lastimp=it;savebest(out);}
      if(it-lastimp>STAG){
        // 2-opt improving descent
        int improved=1,pas=0;
        while(improved && pas++<3){ improved=0;
          for(int i=1;i<=N;i++){ for(int j=i+1;j<=N;j++){
            int dE = 4*(A[i][i]-x[i]*y[i]) + 4*(A[j][j]-x[j]*y[j]) + 4*A[i][j]*x[i]*x[j];
            if(dE<0){ flip(i); flip(j); improved=1; }
          }}
          if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(x));savebest(out);}
        }
        memcpy(x,bestx,sizeof(x)); E=bestE; computeY();
        int k=6+rndint(2+par*2);
        for(int t=0;t<k;t++){int p=1+rndint(N);x[p]=-x[p];}
        computeY(); E=computeE(); memset(tabu,0,sizeof(int)*(N+1)); lastimp=it;
      }
    }
  } else { // SA with cycles
    double T0=par*1.0, T1=0.05; long long per = iters/20; if(per<1000) per=1000;
    for(int cy=0; cy<20; cy++){
      double T=T0;
      for(long long t=0;t<per;t++){
        double frac=(double)t/per; T=T0*pow(T1/T0,frac);
        int j=1+rndint(N);
        int dE=4*(A[j][j]-x[j]*y[j]);
        if(dE<=0 || rndd() < exp(-(double)dE/T)){ flip(j);
          if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(x));savebest(out);} }
      }
      memcpy(x,bestx,sizeof(x)); E=bestE; computeY();
      int k=rndint(6);
      for(int t=0;t<k;t++){int p=1+rndint(N);x[p]=-x[p];}
      computeY(); E=computeE();
    }
  }
  fprintf(stderr,"seed %lld mode %d par %d bestE %lld\n",seed,mode,par,bestE);
  savebest(out); return 0;
}
