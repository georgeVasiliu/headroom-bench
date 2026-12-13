#include <stdio.h>
#include <stdlib.h>
#ifndef N
#define N 10
#endif
int a[N],C[N],D[2*N-1],P[N];
int main(void){
  srand(7);
  for(int i=0;i<N;i++)a[i]=(rand()&1)?1:-1;
  for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;}
  for(int s=0;s<2*N-1;s++){int c=0;for(int i=0;i<N;i++){int j=s-i;if(j>=0&&j<N)c+=a[i]*a[j];}D[s]=c;}
  for(int j=0;j<N;j++){int c=0;for(int k=1;k<N;k++){int s=0;if(j-k>=0)s+=a[j-k];if(j+k<N)s+=a[j+k];c+=C[k]*s;}P[j]=c;}
  for(int j=0;j<N;j++){
    long long Q=0, PP=0, dd=0;
    for(int k=1;k<N;k++){int s=0;if(j-k>=0)s+=a[j-k];if(j+k<N)s+=a[j+k];Q+=(long long)s*s;PP+=(long long)C[k]*s;dd+=-4LL*C[k]*a[j]*s+4LL*s*s;}
    printf("j=%d P=%d PP=%lld Q=%lld N-3+2D2j=%d  delta=%lld formula=%lld\n",j,P[j],PP,Q,N-3+2*D[2*j],dd,-4LL*a[j]*P[j]+4LL*(N-3)+8LL*D[2*j]);
  }
}
