#include <stdio.h>
#include <stdlib.h>
#define N 178
static int A[3*N],a[N],C[N]; static long long E;
int main(){ unsigned s=1; srand(7);
 for(int i=0;i<N;i++){a[i]=(rand()&1)?1:-1;A[N+i]=a[i];}
 for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;}
 E=0;for(int k=1;k<N;k++)E+=(long long)C[k]*C[k];
 for(int t=0;t<5;t++){
  int i=rand()%N; int ai=a[i]; long long d=0; int *Ap=A+N+i;
  for(int k=1;k<N;k++){int s=Ap[k]+Ap[-k];int dc=-2*ai*s;d+=(long long)dc*(2*C[k]+dc);}
  long long E0=E;
  for(int k=1;k<N;k++){int s=Ap[k]+Ap[-k];C[k]+=-2*ai*s;}
  a[i]=-ai;A[N+i]=-ai;
  long long E1=0;for(int k=1;k<N;k++)E1+=(long long)C[k]*C[k];
  long long E2=0;for(int k=1;k<N;k++){int c=0;for(int j=0;j+k<N;j++)c+=a[j]*a[j+k];E2+=(long long)c*c;}
  printf("i=%d pred=%lld actual=%lld recompute=%lld\n",i,d,E1-E0,E2-E0);
  E=E1;
 }
 return 0;}
