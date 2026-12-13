#include <stdio.h>
#include <stdlib.h>
#define N 20
int a[N],C[N],T[N],D[N];
int main(){
  srand(5);
  for(int i=0;i<N;i++) a[i]=(rand()&1)?1:-1;
  long long E=0;
  for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;E+=(long long)c*c;}
  for(int j=0;j<N;j++){int t=0;int lim=j<N-1-j?j:N-1-j;for(int k=1;k<=lim;k++)t+=a[j-k]*a[j+k];T[j]=t;}
  for(int j=0;j<N;j++){
    int s=0;
    for(int i=0;i<j;i++) s+=C[j-i]*a[i];
    for(int i=j+1;i<N;i++) s+=C[i-j]*a[i];
    D[j]=-4*a[j]*s+4*(N-1)+8*T[j];
  }
  // verify
  for(int j=0;j<N;j++){
    int a2[N]; for(int i=0;i<N;i++) a2[i]=a[i]; a2[j]=-a2[j];
    long long E2=0;
    for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a2[i]*a2[i+k];E2+=(long long)c*c;}
    printf("j=%d D=%d actual=%lld %s\n",j,D[j],E2-E,(D[j]==E2-E)?"OK":"BAD");
  }
  return 0;
}
