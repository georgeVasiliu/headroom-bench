#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int N;
int L[64];
int main(int argc,char**argv){
  N=atoi(argv[1]);
  for(int d=1;d<=N;d++) L[d]=N/d;
  long long best=1LL<<62; int bestx=0;
  int x[64];
  unsigned long long total=1ULL<<N;
  for(unsigned long long m=0;m<total;m++){
    for(int i=1;i<=N;i++) x[i]= (m>>(i-1))&1?1:-1;
    long long E=0;
    for(int d=1;d<=N;d++){ int t=0; for(int i=d;i<=N;i+=d){ t+=x[i]; E+=(long long)t*t; } if(E>=best) break; }
    if(E<best){best=E;bestx=1;}
  }
  long long lb=0; for(int d=1;d<=N;d++) lb+=(L[d]+1)/2;
  printf("N=%d opt=%lld LB=%lld ratio=%.3f\n",N,best,lb,(double)best/lb);
  return 0;
}
