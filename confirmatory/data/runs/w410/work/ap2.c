#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 650
static int A[N][N];
static int K[N+1];
static int x[N], g[N], tabu[N];
static long long bestE=1LL<<62; static int bestx[N];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static double TL=100.0;
static double now(){return (double)clock()/CLOCKS_PER_SEC;}
static void save(){
  FILE*f=fopen("best.txt","w"); for(int q=0;q<N;q++) fputc(bestx[q]>0?'+':'-',f); fclose(f);
  FILE*f2=fopen("bestE.txt","w"); fprintf(f2,"%lld\n",bestE); fclose(f2);
}
static long long computeE(int*xx){
  long long E=0;
  for(int i=0;i<N;i++){long long s=0;for(int j=0;j<N;j++) s+=(long long)A[i][j]*xx[i]*xx[j]; E+=s;}
  return E;
}
static void initg(){
  for(int i=0;i<N;i++){int s=0;const int*row=A[i];for(int j=0;j<N;j++) if(j!=i) s+=row[j]*x[j]; g[i]=s;}
}
static long long curE(){
  long long E=0; for(int i=0;i<N;i++) E+= (long long)A[i][i] + (long long)x[i]*g[i]; return E;
}
// tabu search from current x, run for iters, return best E found (x left at best)
static long long tabu_run(long long iters){
  initg();
  long long E=curE();
  long long be=E; int bx[N]; memcpy(bx,x,sizeof(x));
  for(int i=0;i<N;i++) tabu[i]=0;
  int tenure = 6 + (int)(rnd()%14);
  for(long long it=0; it<iters; it++){
    int bi=-1; long long bd=1LL<<62;
    for(int i=0;i<N;i++){
      long long d=-4LL*x[i]*g[i];
      if(tabu[i]>it && E+d>=be) continue;
      if(d<bd){bd=d;bi=i;}
    }
    if(bi<0){for(int i=0;i<N;i++){long long d=-4LL*x[i]*g[i]; if(d<bd){bd=d;bi=i;}}}
    int i=bi; int xi=x[i];
    E+=bd; x[i]=-xi;
    for(int j=0;j<N;j++) if(j!=i) g[j]+= -2*xi*A[j][i];
    tabu[i]= (int)(it + tenure + rnd()%10);
    if(E<be){be=E; memcpy(bx,x,sizeof(x));}
  }
  memcpy(x,bx,sizeof(x));
  return be;
}
int main(int argc,char**argv){
  if(argc>1) TL=atof(argv[1]);
  for(int d=1;d<=N;d++) K[d]=N/d;
  memset(A,0,sizeof(A));
  for(int d=1;d<=N;d++){
    int k=K[d];
    for(int a=1;a<=k;a++)for(int b=1;b<=k;b++){
      int m=a>b?a:b; A[a*d-1][b*d-1]+= k-m+1;
    }
  }
  long long rounds=0;
  while(now()<TL){
    // random init
    for(int i=0;i<N;i++) x[i]=(rnd()&1)?1:-1;
    long long be=tabu_run(60000);
    rounds++;
    if(be<bestE){bestE=be;memcpy(bestx,x,sizeof(x));save();printf("t=%.1f new best %lld (round %lld)\n",now(),bestE,rounds);fflush(stdout);}
    // ILS on this solution
    for(int k=0;k<3;k++){
      // perturb from bestx
      memcpy(x,bestx,sizeof(x));
      int p=3+(int)(rnd()%12);
      for(int q=0;q<p;q++){int i=rnd()%N; x[i]=-x[i];}
      long long e2=tabu_run(30000);
      if(e2<bestE){bestE=e2;memcpy(bestx,x,sizeof(x));save();printf("t=%.1f ILS new best %lld\n",now(),bestE);fflush(stdout);}
    }
  }
  printf("FINAL %lld\n",bestE);
  return 0;
}
