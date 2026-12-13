#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 178
static int a[N+2],C[N+2],S[N+2],R[N+2],base[N+2]; static long long E;
static void compute(void){ long long e=0;
  for(int k=1;k<N;k++){ int c=0; for(int i=1;i+k<=N;i++) c+=a[i]*a[i+k]; C[k]=c; e+=(long long)c*c; } E=e; }
static void computeR(void){ memset(R,0,sizeof(int)*(N+2));
  for(int k=1;2*k<N;k++) for(int j=k+1;j+k<=N;j++) R[j]+=a[j-k]*a[j+k]; }
static void computeS(void){ memset(S,0,sizeof(int)*(N+2));
  for(int k=1;k<N;k++){ int c=C[k]; int hi=N-k;
    for(int j=1;j<=hi;j++) S[j]+=c*a[j+k];
    for(int j=k+1;j<=N;j++) S[j]+=c*a[j-k]; } }
static void scan(int*d){ computeS(); computeR(); for(int j=1;j<=N;j++) d[j]=-4*a[j]*S[j]+base[j]+8*R[j]; }
static void apply_flip(int j){ int aj=a[j]; int kmax=(j-1>N-j)?(j-1):(N-j);
  for(int k=1;k<=kmax;k++){ int s2=0; if(j+k<=N) s2+=a[j+k]; if(j-k>=1) s2+=a[j-k]; C[k]+=-2*aj*s2; } a[j]=-aj; }
int main(){ int d0[N+2],d1[N+2];
  srand(7); for(int i=1;i<=N;i++) a[i]=(rand()&1)?1:-1;
  for(int j=1;j<=N;j++){ int km=(j-1>N-j)?(j-1):(N-j); int both=(j-1<N-j)?(j-1):(N-j); base[j]=4*km+4*both; }
  compute();
  for(int t=0;t<4;t++){
    scan(d0);
    int bi=0,bj=0; long long bd=0;
    for(int i=1;i<=N;i++){ apply_flip(i); scan(d1);
      for(int j=1;j<=N;j++){ if(j==i)continue; long long v=d0[i]+d1[j]; if(v<bd){bd=v;bi=i;bj=j;} }
      apply_flip(i); }
    printf("pair (%d,%d) predicted %lld\n",bi,bj,bd);
    long long before=E;
    apply_flip(bi); apply_flip(bj);
    compute();  /* from scratch */
    printf("  actual delta %lld\n", E-before);
  }
  return 0; }
