#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#define N 650
#define POOL 10
static int A[N+1][N+1];
static int x[N+1], y[N+1];
static long long E, bestE;
static int bestx[N+1];
static int pool[POOL][N+1]; static long long poolE[POOL]; static int npool=0;
static unsigned long long rs;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static inline int rndint(int n){ return (int)(rnd()%(unsigned long long)n); }
static void buildA(){
  memset(A,0,sizeof(A));
  for(int d=1;d<=N;d++){int L=N/d;
    for(int k1=1;k1<=L;k1++){int i=k1*d;
      for(int k2=1;k2<=L;k2++){int j=k2*d; A[i][j]+= L-((k1>k2)?k1:k2)+1;}}}
}
static void computeY(){for(int i=1;i<=N;i++){long long s=0;for(int j=1;j<=N;j++)s+=(long long)A[i][j]*x[j];y[i]=(int)s;}}
static long long computeE(){long long e=0;for(int i=1;i<=N;i++)e+=(long long)x[i]*y[i];return e;}
static void savebest(const char*path){FILE*f=fopen(path,"w");for(int i=1;i<=N;i++)fputc(bestx[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
static inline void flip(int j){int xj=x[j];int dE=4*(A[j][j]-x[j]*y[j]);x[j]=-xj;for(int i=1;i<=N;i++)y[i]+=-2*xj*A[i][j];E+=dE;}
static void addpool(){
  // insert x with energy E into pool (dedup by energy)
  if(npool<POOL){ memcpy(pool[npool],x,sizeof(x)); poolE[npool]=E; npool++; }
  else { int worst=0; for(int i=1;i<POOL;i++) if(poolE[i]>poolE[worst]) worst=i;
    if(E<poolE[worst]){memcpy(pool[worst],x,sizeof(x));poolE[worst]=E;} }
}
int main(int argc,char**argv){
  long long seed=argc>1?atoll(argv[1]):1;
  long long iters=argc>2?atoll(argv[2]):100000000;
  int par=argc>3?atoi(argv[3]):14;
  const char*out=argc>4?argv[4]:"o.txt";
  const char*init=argc>5?argv[5]:"rand";
  rs=seed*2654435761ULL+88172645463325252ULL; if(!rs)rs=1; for(int i=0;i<10;i++)rnd();
  buildA();
  if(strcmp(init,"rand")==0){for(int i=1;i<=N;i++)x[i]=rnd()&1?1:-1;}
  else{FILE*f=fopen(init,"r");int c,i=1;while((c=fgetc(f))!=EOF&&i<=N){if(c=='+')x[i++]=1;else if(c=='-')x[i++]=-1;}fclose(f);while(i<=N)x[i++]=1;}
  computeY(); E=computeE(); bestE=E; memcpy(bestx,x,sizeof(x)); addpool(); savebest(out);
  int *tabu=calloc(N+1,sizeof(int)); long long lastimp=0;
  for(long long it=0; it<iters; it++){
    int bestj=-1,bestdE=INT_MAX;
    for(int j=1;j<=N;j++){int dE=4*(A[j][j]-x[j]*y[j]);
      if(tabu[j]>it && !(E+dE<bestE))continue;
      if(dE<bestdE){bestdE=dE;bestj=j;}}
    if(bestj<0)bestj=1+rndint(N);
    flip(bestj); tabu[bestj]=(int)(it+par+rndint(par+1));
    if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(x));savebest(out);lastimp=it;}
    if(it-lastimp>1200){
      addpool();
      // 2-opt improving descent
      int improved=1,pas=0;
      while(improved&&pas++<3){improved=0;
        for(int i=1;i<=N;i++)for(int j=i+1;j<=N;j++){
          int dE=4*(A[i][i]-x[i]*y[i])+4*(A[j][j]-x[j]*y[j])+4*A[i][j]*x[i]*x[j];
          if(dE<0){flip(i);flip(j);improved=1;}}
        if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(x));savebest(out);}
      }
      addpool();
      // pick a pool member
      int pi=rndint(npool); memcpy(x,pool[pi],sizeof(x)); E=poolE[pi]; computeY();
      int typ=rndint(3);
      if(typ==0){int k=4+rndint(40);for(int t=0;t<k;t++){int p=1+rndint(N);x[p]=-x[p];}}
      else if(typ==1){int st=1+rndint(N);int len=3+rndint(80);for(int t=st;t<st+len&&t<=N;t++)x[t]=-x[t];}
      else {int k=2+rndint(4);for(int t=0;t<k;t++){int p=1+rndint(N);x[p]=-x[p];} int st=1+rndint(N);int len=3+rndint(40);for(int t=st;t<st+len&&t<=N;t++)x[t]=-x[t];}
      computeY(); E=computeE();
      if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(x));savebest(out);}
      memset(tabu,0,sizeof(int)*(N+1)); lastimp=it;
    }
  }
  fprintf(stderr,"seed %lld bestE %lld\n",seed,bestE);
  savebest(out); return 0;
}
