#include <stdio.h>
#include <stdlib.h>
#define N 178
int main(){
  int p=179; int chi[179];
  for(int i=0;i<p;i++)chi[i]=-1;
  for(long long x=1;x<p;x++)chi[(x*x)%p]=1;
  long long bestE=1LL<<60; int bestr=0;
  for(int r=0;r<p;r++){
    int a[N];
    for(int i=0;i<N;i++) a[i]=chi[(i+r)%p];
    long long e=0;
    for(int k=1;k<N;k++){long long c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];e+=c*c;}
    if(e<bestE){bestE=e;bestr=r;}
    if(r<3) printf("rot %d E=%lld F=%.3f\n",r,e,31684.0/(2.0*e));
  }
  printf("best rot %d E=%lld F=%.3f\n",bestr,bestE,31684.0/(2.0*bestE));
  return 0;
}
