#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static int x[N+1], L[N+1];
static int S[N+1][N+1], T[N+1][N+1];
static int *divs[N+1]; static int ndiv[N+1];
static long long E;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int n){return (int)(rnd()%(unsigned)n);}
static inline double rndd(){return (rnd()>>11)*(1.0/9007199254740992.0);}
static long long bestE=1LL<<62; static int bestx[N+1];
static long long lastSaveE=1LL<<62;
static void init_tables(){
  for(int d=1;d<=N;d++){L[d]=N/d; ndiv[d]=0;}
  for(int d=1;d<=N;d++)for(int k=d;k<=N;k+=d)ndiv[k]++;
  for(int k=1;k<=N;k++){divs[k]=malloc(sizeof(int)*ndiv[k]);ndiv[k]=0;}
  for(int d=1;d<=N;d++)for(int k=d;k<=N;k+=d)divs[k][ndiv[k]++]=d;
}
static void rebuild(){E=0;
  for(int d=1;d<=N;d++){int t=0;for(int i=1;i<=L[d];i++){t+=x[i*d];S[d][i]=t;E+=(long long)t*t;}
    int s=0;for(int j=L[d];j>=1;j--){s+=S[d][j];T[d][j]=s;}}}
static inline long long delta(int k){long long dl=0;int xk=x[k];
  for(int t=0;t<ndiv[k];t++){int d=divs[k][t];int j=k/d;dl += -4LL*xk*T[d][j]+4LL*(L[d]-j+1);}return dl;}
static inline void apply(int k){int xk=x[k];
  for(int t=0;t<ndiv[k];t++){int d=divs[k][t];int j=k/d;int Ld=L[d];
    for(int q=1;q<=j;q++)T[d][q]-=2*xk*(Ld-j+1);
    for(int q=j+1;q<=Ld;q++)T[d][q]-=2*xk*(Ld-q+1);
    for(int m=j;m<=Ld;m++)S[d][m]-=2*xk;}
  x[k]=-xk;}
static char outfile[256]="best.txt";
static void save(){
  FILE*f=fopen(outfile,"w"); for(int i=1;i<=N;i++)fputc(bestx[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
}
static void record(){
  if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(x));
    if(E<lastSaveE){lastSaveE=E;save();}}
}
static int order[N+1];
static void greedy(){
  int improved=1;
  while(improved){
    improved=0;
    for(int i=1;i<=N;i++)order[i]=i;
    for(int i=N;i>1;i--){int j=1+rndi(i);int t=order[i];order[i]=order[j];order[j]=t;}
    for(int i=1;i<=N;i++){int k=order[i];long long d=delta(k); if(d<0){apply(k);E+=d;improved=1;}}
    record();
  }
}

int main(int argc,char**argv){
  init_tables();
  if(argc>5)strcpy(outfile,argv[5]);
  if(argc>1)rs=strtoull(argv[1],0,10)*2654435761ULL+12345;
  double tlimit = argc>2? atof(argv[2]) : 5.0;
  int TEN = argc>3? atoi(argv[3]) : 10;
  int TEN2 = argc>4? atoi(argv[4]) : 3;
  long long iters=0;
  clock_t t0=clock();
  static int tabu[N+1];
  #define TIMEOK ((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit)
  while(TIMEOK){
    for(int i=1;i<=N;i++) x[i]= (rnd()&1)?1:-1;
    rebuild(); greedy();
    for(int i=1;i<=N;i++)tabu[i]=0;
    long long it=0;
    long long bestlocal=bestE;
    while(TIMEOK){
      it++; iters++;
      long long bd=1LL<<60; int bk=-1;
      for(int k=1;k<=N;k++){
        long long d=delta(k);
        if(tabu[k]>it && !(E+d<bestE)) continue;
        if(d<bd){bd=d;bk=k;}
      }
      if(bk<0){ // all tabu
        for(int k=1;k<=N;k++)tabu[k]=0; continue;
      }
      E+=bd; apply(bk); tabu[bk]=it+TEN+rndi(TEN2);
      record();
      if(it%2000==0){ // diversification: restart if no improvement for long
        if(bestE<bestlocal){bestlocal=bestE;}
      }
      if(it>200000) break;
    }
  }
  printf("best %lld iters %lld\n",bestE,iters);
  return 0;
}
