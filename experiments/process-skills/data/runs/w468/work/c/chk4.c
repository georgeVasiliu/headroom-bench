#include <stdio.h>
#include <stdlib.h>
static int N=10,a[64],C[64];
static long long Efull(void){long long e=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];e+=(long long)c*c;}return e;}
int main(){
  srand(3);
  for(int p=0;p<N;p++)a[p]=(rand()&1)?1:-1;
  for(int i=0;i<N;i++)printf("%d ",a[i]);printf("\n");
  for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;}
  for(int j=0;j<N;j++){
    long long d1=0;
    for(int k=1;k<N;k++){int s=0;if(j-k>=0)s+=a[j-k];if(j+k<N)s+=a[j+k];int d=-2*a[j]*s;d1+=2LL*C[k]*d+(long long)d*d;}
    long long t=0;
    for(int i=0;i<N;i++) if(i!=j) t+=C[abs(i-j)]*a[i];
    int mj=(j<N-1-j)?j:(N-1-j);
    int S=0; for(int k=1;k<=mj;k++) S+=a[j-k]*a[j+k];
    int z=(j>N-1-j)?j:(N-1-j) - (mj-S)/2;
    long long d2=-4LL*a[j]*t+16LL*z;
    long long E0=Efull(); a[j]=-a[j]; long long E1=Efull(); a[j]=-a[j];
    printf("j=%d d1=%lld d2=%lld brute=%lld %s\n",j,d1,d2,E1-E0,(d1==E1-E0)?"d1ok":"d1BAD");
  }
  return 0;
}
