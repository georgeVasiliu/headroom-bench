#include <stdio.h>
#include <stdlib.h>
#include <limits.h>
#define N 20
int a[N],C[N],T[N],D[N];
signed char DI[N][N];
void computeC(void){for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;}}
void computeT(void){for(int j=0;j<N;j++){int t=0;int lim=j<N-1-j?j:N-1-j;for(int k=1;k<=lim;k++)t+=a[j-k]*a[j+k];T[j]=t;}}
long long Eall(void){long long e=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];e+=(long long)c*c;}return e;}
int main(){
  srand(7);
  for(int i=0;i<N;i++)a[i]=(rand()&1)?1:-1;
  computeC();computeT();
  for(int j=0;j<N;j++){int s=0;for(int i=0;i<j;i++)s+=C[j-i]*a[i];for(int i=j+1;i<N;i++)s+=C[i-j]*a[i];D[j]=-4*a[j]*s+4*(N-1)+8*T[j];}
  for(int i=0;i<N;i++){int ai=a[i];for(int k=1;k<N;k++){int s=0,j;j=i-k;if(j>=0)s+=a[j];j=i+k;if(j<N)s+=a[j];DI[i][k]=(signed char)(-2*ai*s);}}
  long long best=LLONG_MAX;int bi=-1,bj=-1;
  for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){
    int dot=0;for(int k=1;k<N;k++)dot+=DI[i][k]*DI[j][k];
    int m=j-i;long long d=(long long)D[i]+D[j]+2*(long long)dot;
    int c=4*a[i]*a[j];int dm=DI[i][m]+DI[j][m];
    d+=2LL*C[m]*c+(long long)(dm+c)*(dm+c)-(long long)dm*dm;
    if(d<best){best=d;bi=i;bj=j;}
  }
  long long bb=LLONG_MAX;int pi=-1,pj=-1;long long E0=Eall();
  for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){
    a[i]=-a[i];a[j]=-a[j];long long e=Eall();a[i]=-a[i];a[j]=-a[j];
    if(e-E0<bb){bb=e-E0;pi=i;pj=j;}
  }
  printf("formula=%lld (%d,%d) brute=%lld (%d,%d) %s\n",best,bi,bj,bb,pi,pj,best==bb?"OK":"MISMATCH");
  return 0;
}
