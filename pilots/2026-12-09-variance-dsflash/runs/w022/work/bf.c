#include <stdio.h>
#include <stdlib.h>
#ifndef NN
#define NN 20
#endif
#define N NN
int a[N];
int main(){
  long long bestE=1LL<<60; int besta[N];
  unsigned long long total=1ULL<<(N-1);
  for(unsigned long long m=0;m<total;m++){
    a[0]=1;
    for(int i=1;i<N;i++) a[i]=((m>>(i-1))&1)?1:-1;
    long long e=0;
    for(int k=1;k<N;k++){long long c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];e+=c*c;}
    if(e<bestE){bestE=e;for(int i=0;i<N;i++)besta[i]=a[i];}
  }
  printf("N=%d optE=%lld F=%.3f seq=",N,bestE,(double)N*N/(2.0*bestE));
  for(int i=0;i<N;i++)putchar(besta[i]>0?'+':'-');putchar('\n');
  return 0;
}
