#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 178
static int a[N],c[N]; static long long E;
static unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long xr(){unsigned long long x=rngstate;x^=x<<13;x^=x>>7;x^=x<<17;rngstate=x;return x;}
static void compute(){for(int k=1;k<N;k++){int s=0;for(int i=0;i+k<N;i++)s+=a[i]*a[i+k];c[k]=s;}long long e=0;for(int k=1;k<N;k++)e+=(long long)c[k]*c[k];E=e;}
static int delta_[N];
static long long deltaE(int j){long long d=0;int aj=a[j];for(int k=1;k<N;k++){int t=0;if(j+k<N)t+=a[j+k];if(j-k>=0)t+=a[j-k];int dk=-2*aj*t;delta_[k]=dk;d+=2LL*c[k]*dk+(long long)dk*dk;}return d;}
int main(){for(int i=0;i<N;i++)a[i]=(xr()&1)?1:-1;compute();
 for(int it=0;it<20000;it++){int j=(int)(xr()%N);long long d=deltaE(j);a[j]=-a[j];for(int k=1;k<N;k++)c[k]+=delta_[k];E+=d;
  if(it%1000==999){long long e2=0;int cc[N];for(int k=1;k<N;k++){int s=0;for(int i=0;i+k<N;i++)s+=a[i]*a[i+k];cc[k]=s;e2+=(long long)s*s;if(cc[k]!=c[k]){printf("MISMATCH k=%d\n",k);return 1;}}if(e2!=E){printf("E mismatch %lld %lld\n",e2,E);return 1;}}
 }
 printf("OK E=%lld\n",E);return 0;}
