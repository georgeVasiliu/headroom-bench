#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 8
#define NB (4*N+8)
static int abuf[NB];
#define A(i) abuf[(i)+2*N]
static int R[2*N+2], U[2*N+2], RA[N+4];
static long E;
static long directE(void){ long e=0; for(int k=1;k<N;k++){int c=0; for(int i=1;i+k<=N;i++)c+=A(i)*A(i+k); e+=(long)c*c;} return e; }
int main(void){
  memset(abuf,0,sizeof abuf);
  srand(1);
  for(int i=1;i<=N;i++) A(i)=rand()%2?1:-1;
  for(int s=-N;s<=N;s++){int v=0; for(int i=1;i<=N;i++){int j=i+s; if(j>=1&&j<=N)v+=A(i)*A(j);} R[s+N]=v;}
  for(int s=0;s<=2*N;s++){int v=0; for(int i=1;i<=N;i++){int j=s-i; if(j>=1&&j<=N)v+=A(i)*A(j);} U[s]=v;}
  for(int p=1;p<=N;p++){int v=0; for(int k=-N+1;k<=N-1;k++){int j=p+k; if(j>=1&&j<=N)v+=R[k+N]*A(j);} RA[p]=v;}
  E=directE();
  printf("E=%ld\n",E);
  long e0=E;
  for(int p=1;p<=N;p++){
    A(p)=-A(p); long e1=directE(); A(p)=-A(p);
    long fast=-4L*A(p)*(RA[p]-N*A(p))+4L*N+4*U[2*p]-8;
    printf("p=%d true=%ld fast=%ld  RA=%d N*A=%d U2p=%d\n",p,e1-e0,fast,RA[p],N*A(p),U[2*p]);
  }
  return 0;
}
