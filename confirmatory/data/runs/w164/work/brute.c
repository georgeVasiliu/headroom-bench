#include <stdio.h>
#include <stdlib.h>
#include <math.h>
int N;
int x[64];
long long energy(void){
  long long E=0;
  for(int d=1;d<=N;d++){int t=0;for(int i=d;i<=N;i+=d){t+=x[i];E+=(long long)t*t;}}
  return E;
}
int main(int argc,char**argv){
  N=atoi(argv[1]);
  long long best=(long long)1e18;
  unsigned long long M=1ULL<<N;
  for(unsigned long long m=0;m<M;m++){
    for(int i=1;i<=N;i++) x[i]= (m>>(i-1))&1 ? 1:-1;
    long long e=energy();
    if(e<best)best=e;
  }
  double nl=N*log((double)N);
  printf("N=%d bestE=%lld  E/(NlnN)=%.3f  E/N=%.2f\n",N,best,best/nl,(double)best/N);
  return 0;
}
