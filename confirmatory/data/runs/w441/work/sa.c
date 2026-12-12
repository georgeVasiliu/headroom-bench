#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <math.h>
#define N 650
#ifndef STAG
#define STAG 2000
#endif
static int A[N+1][N+1];
static int x[N+1], y[N+1], Ld[N+1];
static long long E, bestE;
static int bestx[N+1];
static unsigned long long rs;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static inline int rndint(int n){ return (int)(rnd()%(unsigned long long)n); }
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
  FILE*f=fopen(path,"w");
  for(int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
int main(int argc,char**argv){
  long long seed = argc>1?atoll(argv[1]):12345;
  long long iters = argc>2?atoll(argv[2]):2000000;
  int tenure = argc>3?atoi(argv[3]):12;
  const char*out = argc>4?argv[4]:"best.txt";
  const char*init = argc>5?argv[5]:"rand";
  rs = seed*2654435761ULL + 88172645463325252ULL; if(!rs) rs=1;
  for(int i=0;i<10;i++) rnd();
  buildA();
  if(strcmp(init,"rand")==0){ for(int i=1;i<=N;i++) x[i]= rnd()&1?1:-1; }
  else { // read file
    FILE*f=fopen(init,"r"); int c,i=1; while((c=fgetc(f))!=EOF && i<=N){ if(c=='+')x[i++]=1; else if(c=='-')x[i++]=-1;} fclose(f);
    while(i<=N) x[i++]=1;
  }
  computeY(); E=computeE(); bestE=E; memcpy(bestx,x,sizeof(x));
  int *tabu=calloc(N+1,sizeof(int));
  long long lastimp=0;
  for(long long it=0; it<iters; it++){
    int bestj=-1; int bestdE=INT_MAX;
    for(int j=1;j<=N;j++){
      int dE = 4*(A[j][j] - x[j]*y[j]);
      if(tabu[j]>it && !(E+dE<bestE)) continue;
      if(dE<bestdE){bestdE=dE;bestj=j;}
    }
    if(bestj<0){ // all tabu
      bestj=1+rndint(N); bestdE=4*(A[bestj][bestj]-x[bestj]*y[bestj]);
    }
    int j=bestj, xj=x[j];
    x[j]=-xj;
    for(int i=1;i<=N;i++) y[i] += -2*xj*A[i][j];
    E += bestdE;
    tabu[j]= (int)(it+tenure+rndint(tenure+1));
    if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(x));lastimp=it; savebest(out);}
    if(it-lastimp > STAG){
      // perturb
      memcpy(x,bestx,sizeof(x)); E=bestE; int k=8+rndint(30);
      for(int t=0;t<k;t++){int p=1+rndint(N);x[p]=-x[p];}
      computeY(); E=computeE();
      memset(tabu,0,sizeof(int)*(N+1));
      lastimp=it;
    }
  }
  fprintf(stderr,"seed %lld bestE %lld\n",seed,bestE);
  savebest(out);
  return 0;
}
