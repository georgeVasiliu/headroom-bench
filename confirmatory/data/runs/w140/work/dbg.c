#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 650
static int M[N+1]; static int *S[N+1]; static int x[N+1];
static int divs[N+1][32]; static int ndiv[N+1];
static long long E;
static unsigned long long rs=12345;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static void init_state(){
  for(int d=1;d<=N;d++){M[d]=N/d;S[d]=malloc(sizeof(int)*(M[d]+1));}
  for(int j=1;j<=N;j++)ndiv[j]=0;
  for(int d=1;d<=N;d++)for(int j=d;j<=N;j+=d)divs[j][ndiv[j]++]=d;
}
static void setx(int *xx){
  memcpy(x,xx,sizeof(int)*(N+1)); E=0;
  for(int d=1;d<=N;d++){int t=0;for(int m=1;m<=M[d];m++){t+=x[m*d];S[d][m]=t;E+=(long long)t*t;}}
}
static long long computeE(){
  long long e=0;
  for(int d=1;d<=N;d++)for(int m=1;m<=M[d];m++)e+=(long long)S[d][m]*S[d][m];
  return e;
}
static inline long long flipdelta(int j){
  long long dl=0; int xj=x[j];
  for(int q=0;q<ndiv[j];q++){int d=divs[j][q];int *s=S[d];int m0=j/d;
    for(int m=m0;m<=M[d];m++){int nv=s[m]-2*xj;dl+=(long long)nv*nv-(long long)s[m]*s[m];}}
  return dl;
}
static inline void doflip(int j){
  int xj=x[j];
  for(int q=0;q<ndiv[j];q++){int d=divs[j][q];int *s=S[d];int m0=j/d;
    for(int m=m0;m<=M[d];m++){s[m]-=2*xj;}}
  x[j]=-xj;
}
int main(){
  init_state(); int xx[N+1]; for(int i=1;i<=N;i++)xx[i]=(i%2)?1:-1; setx(xx);
  printf("E=%lld check=%lld\n",E,computeE());
  for(int k=0;k<100000;k++){int j=1+rnd()%N; long long dl=flipdelta(j); doflip(j); E+=dl;
    if(k%10000==0)printf("k=%d E=%lld check=%lld\n",k,E,computeE());}
  return 0;
}
