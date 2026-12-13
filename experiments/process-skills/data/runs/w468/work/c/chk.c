#include <stdio.h>
#include <stdlib.h>
static int N=10,a[64],C[64];
int main(){
  srand(3);
  for(int p=0;p<N;p++)a[p]=(rand()&1)?1:-1;
  for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;}
  for(int j=0;j<N;j++){
    long long d1=0; int t=0;
    for(int k=1;k<N;k++){int s=0;if(j-k>=0)s+=a[j-k];if(j+k<N)s+=a[j+k];int d=-2*a[j]*s;d1+=2LL*C[k]*d+(long long)d*d;}
    for(int k=1;k<N;k++){int idx=j+k;if(idx>=N)break;t+=C[k]*a[idx];}
    int z=(j>N-1-j)?j:(N-1-j);
    long long d2=-8LL*a[j]*t+16LL*z;
    printf("j=%d d1=%lld d2=%lld\n",j,d1,d2);
  }
  return 0;
}
