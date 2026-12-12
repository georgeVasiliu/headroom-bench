#include <stdio.h>
#include <stdlib.h>
#define N 20
int a[N];
int main(){
  long long best=1LL<<60; unsigned bestm=0;
  for(unsigned long m=0;m<(1u<<N);m++){
    for(int i=0;i<N;i++) a[i]= (m>>i&1)?1:-1;
    long long e=0;
    for(int k=1;k<N;k++){long long c=0;for(int i=0;i<N-k;i++)c+=a[i]*a[i+k];e+=c*c;}
    if(e<best){best=e;bestm=m;}
  }
  printf("n=%d optE=%lld mask=%u\n",N,best,bestm);
}
