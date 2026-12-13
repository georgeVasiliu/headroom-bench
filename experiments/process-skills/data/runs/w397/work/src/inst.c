#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#define N 178
int a[N],C[N];
int main(){ unsigned long long rs=12345; long long it=0; double t0=(double)clock()/CLOCKS_PER_SEC;
  for(int i=0;i<N;i++){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;a[i]=(rs&1)?1:-1;}
  for(int k=1;k<N;k++){int x=0;for(int i=0;i<N-k;i++)x+=a[i]*a[i+k];C[k]=x;}
  volatile long long sink=0;
  while((double)clock()/CLOCKS_PER_SEC - t0 < 2.0){
    for(int i=0;i<N;i++){
      int ai=a[i]; long long delta=0;
      int kmax=(i<N-1-i)?i:N-1-i;
      for(int k=1;k<=kmax;k++){int s=a[i-k]+a[i+k]; delta += -4LL*ai*C[k]*s+4LL*s*s;}
      for(int k=kmax+1;k<N;k++){int s=0; if(i-k>=0)s+=a[i-k]; if(i+k<N)s+=a[i+k]; if(s) delta+=-4LL*ai*C[k]*s+4LL*s*s;}
      sink+=delta;
    }
    it++;
  }
  printf("iters/sec=%.0f\n", it/2.0);
}
