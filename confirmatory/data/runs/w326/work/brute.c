#include <stdio.h>
#include <stdlib.h>
int N;
int x[40];
long long E;
long long best; int bestx[40];
long long sumceil;
int main(int argc,char**argv){
  N=atoi(argv[1]);
  sumceil=0; for(int d=1;d<=N;d++){ int L=N/d; sumceil += (L+1)/2; }
  best=-1;
  for(long long mask=0; mask < (1LL<<N); mask++){
    for(int i=1;i<=N;i++) x[i] = ((mask>>(i-1))&1)? 1:-1;
    E=0;
    for(int d=1;d<=N;d++){ long long t=0; for(int i=d;i<=N;i+=d){ t+=x[i]; E+=t*t; } }
    if(best<0||E<best){ best=E; for(int i=1;i<=N;i++) bestx[i]=x[i]; }
  }
  printf("N=%d best=%lld sumceil=%lld ratio=%.3f  seq=",N,best,sumceil,(double)best/sumceil);
  for(int i=1;i<=N;i++) putchar(bestx[i]>0?'+':'-');
  printf("\n");
  return 0;
}
