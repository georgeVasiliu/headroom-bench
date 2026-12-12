#include <stdio.h>
#include <stdlib.h>
#include <limits.h>
#ifndef N
#define N 20
#endif
int a[N+1];
int main(){
  long best=INT_MAX; int bs[N+1];
  unsigned long long tot=1ULL<<(N-1);
  for(unsigned long long m=0;m<tot;m++){
    a[1]=1;
    for(int i=2;i<=N;i++) a[i]= (m>>(i-2))&1 ? 1:-1;
    long E=0;
    for(int k=1;k<N;k++){ int c=0; for(int i=1;i<=N-k;i++) c+=a[i]*a[i+k]; E+=(long)c*c; }
    if(E<best){best=E; for(int i=1;i<=N;i++) bs[i]=a[i];}
  }
  printf("n=%d best E=%ld seq=",N,best);
  for(int i=1;i<=N;i++) putchar(bs[i]>0?'+':'-');
  printf("\n");
  return 0;
}
