#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 650
static int x[N+1];
static int M[N+1];
static int *S[N+1];
static int divs[N+1][24]; static int ndiv[N+1];
static int *T[N+1]; /* suffix sums T[d][j]=sum_{m>=j} S[d][m], j=1..M+1 */
static long long E;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int n){return (int)(rnd()%(unsigned)n);}
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}

static void recomputeT(void){
  for(int d=1;d<=N;d++){int m=M[d];long long s=0;T[d][m+1]=0;for(;m>=1;m--){s+=S[d][m];T[d][m]=(int)s;}}
}
static long long delta(int i){
  long long acc=0;int xi=x[i];
  for(int k=0;k<ndiv[i];k++){int d=divs[i][k];int j=i/d;acc+=-4LL*xi*T[d][j]+4LL*(M[d]-j+1);}
  return acc;
}
static void apply(int i){
  int xi=x[i];
  for(int k=0;k<ndiv[i];k++){int d=divs[i][k];int j=i/d;for(int m=j;m<=M[d];m++){int s=S[d][m];E-=(long long)s*s;s-=2*xi;S[d][m]=s;E+=(long long)s*s;}}
  x[i]=-xi;
}
static long long computeE(void){
  long long e=0;
  for(int d=1;d<=N;d++){int t=0;for(int m=1;m<=M[d];m++){t+=S[d][m];e+=(long long)t*t;}}
  return e;
}
static void setx(const int*xx){
  for(int i=1;i<=N;i++)x[i]=xx[i];
  for(int d=1;d<=N;d++){int t=0;for(int m=1;m<=M[d];m++){t+=x[m*d];S[d][m]=t;}}
  E=computeE();
}
static int bestx[N+1];
int main(int argc,char**argv){
  double budget = argc>1?atof(argv[1]):10.0;
  if(argc>2) rs = strtoull(argv[2],0,10);
  for(int i=1;i<=N;i++)for(int d=1;d<=N;d+=i)divs[i][ndiv[i]++]=d;
  for(int d=1;d<=N;d++){M[d]=N/d;S[d]=malloc(sizeof(int)*(M[d]+2));T[d]=malloc(sizeof(int)*(M[d]+2));}
  double t0=now();
  long long bestE=1LL<<60;
  int cur[N+1];
  for(int i=1;i<=N;i++)cur[i]=(rnd()&1)?1:-1;
  setx(cur); bestE=E; memcpy(bestx,x,sizeof x);
  double lastimp=t0;
  long long iters=0;
  while(now()-t0<budget){
    /* best-improvement descent */
    int improved=1;
    while(improved){
      improved=0; recomputeT();
      long long bd=0; int bi=0;
      for(int i=1;i<=N;i++){long long d=delta(i); if(d<bd||(d==bd&&bi==0&&d<0)){bd=d;bi=i;}}
      if(bi){apply(bi); improved=1; iters++;}
    }
    if(E<bestE){bestE=E;memcpy(bestx,x,sizeof x);lastimp=now();
      FILE*f=fopen("best.txt","w");for(int i=1;i<=N;i++)fputc(x[i]>0?'+':'-',f);fputc('\n',f);fclose(f);
      printf("E=%lld t=%.2f\n",E,now()-t0);fflush(stdout);}
    /* kick */
    int k=1+rndi(8);
    for(int t=0;t<k;t++){int i=1+rndi(N);apply(i);}
  }
  printf("final best E=%lld iters=%lld\n",bestE,iters);
  return 0;
}
