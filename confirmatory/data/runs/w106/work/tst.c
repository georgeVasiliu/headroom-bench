#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define N 178
static int n=N;
static signed char a[N],b[3*N+10]; static int C[N],T[N];
static inline uint64_t rnd(uint64_t*s){uint64_t x=*s;x^=x<<13;x^=x>>7;x^=x<<17;*s=x;return x;}
static int energy(signed char*x){int E=0;for(int k=1;k<n;k++){int s=0;for(int i=0;i+k<n;i++)s+=x[i]*x[i+k];E+=s*s;}return E;}
int main(){uint64_t s=99;
 for(int t=0;t<3;t++){
  for(int i=0;i<n;i++)a[i]=(rnd(&s)>>40)&1?1:-1;
  memset(b,0,sizeof b);for(int i=0;i<n;i++)b[n+i]=a[i];
  for(int k=1;k<n;k++){int q=0;for(int i=0;i+k<n;i++)q+=a[i]*a[i+k];C[k]=q;}
  for(int j=0;j<n;j++){int q=0;for(int k=1;k<n;k++){if(j+k<n&&j-k>=0)q+=b[n+j+k]*b[n+j-k];}T[j]=q;}
  int E0=energy(a); int bad=0;
  for(int j=0;j<n;j++){
    int g=0; for(int k=1;k<n;k++) g+=C[k]*(b[n+j+k]+b[n+j-k]);
    int d=-4*a[j]*g+4*(n-1)+8*T[j];
    signed char tmp[N]; memcpy(tmp,a,n); tmp[j]=-tmp[j];
    if(E0+d!=energy(tmp)){bad++; if(bad<3)printf("j=%d pred=%d act=%d\n",j,E0+d,energy(tmp));}
  }
  printf("bad=%d E0=%d\n",bad,E0);
 } return 0;}
