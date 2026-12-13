#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#define N 178
static int a[N+2],C[N+2],S[N+2],consts[N+2];
static long long dE_of(int j){ long long d=0; int aj=a[j]; int kmax=(j-1>N-j)?(j-1):(N-j);
  for(int k=1;k<=kmax;k++){ int s2=0; if(j+k<=N) s2+=a[j+k]; if(j-k>=1) s2+=a[j-k];
    int dc=-2*aj*s2; d+=2*(long long)C[k]*dc+(long long)dc*dc; } return d; }
static void computeS(void){ memset(S,0,sizeof(int)*(N+2));
  for(int k=1;k<N;k++){ int c=C[k]; int hi=N-k;
    for(int j=1;j<=hi;j++) S[j]+=c*a[j+k];
    for(int j=k+1;j<=N;j++) S[j]+=c*a[j-k]; } }
int main(){ srandom(1);
  for(int t=0;t<5;t++){
    for(int i=1;i<=N;i++) a[i]=(rand()&1)?1:-1;
    for(int k=1;k<N;k++){ int c=0; for(int i=1;i+k<=N;i++) c+=a[i]*a[i+k]; C[k]=c; }
    for(int j=1;j<=N;j++){ int km=(j-1>N-j)?(j-1):(N-j); int both=(j-1<N-j)?(j-1):(N-j); consts[j]=16*both+4*(km-both);}
    computeS();
    int bad=0;
    for(int j=1;j<=N;j++){ long long d1=dE_of(j); long long d2=-4LL*a[j]*S[j]+consts[j];
      if(d1!=d2){ printf("MISMATCH j=%d d1=%lld d2=%lld\n",j,d1,d2); bad=1; break; } }
    printf("test %d bad=%d\n",t,bad);
  }
  return 0; }
