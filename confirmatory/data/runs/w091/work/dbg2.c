#include <stdio.h>
#include <stdlib.h>
#define N 178
static int a[N+2],C[N+2],C2[N+2];
static void computeC(int*out){ for(int k=1;k<N;k++){ int s=0; for(int i=1;i<=N-k;i++) s+=a[i]*a[i+k]; out[k]=s; } }
static long long en(int*cc){ long long e=0; for(int k=1;k<N;k++) e+=(long long)cc[k]*cc[k]; return e; }
int main(){ srand(7); for(int i=1;i<=N;i++) a[i]=(rand()&1)?1:-1;
  computeC(C);
  for(int j=1;j<=N;j+=37){
    /* brute delta */
    a[j]=-a[j]; computeC(C2); a[j]=-a[j];
    long long brute = en(C2)-en(C);
    /* formula */
    int aj=a[j]; long long t=0;
    for(int k=1;k<N;k++){ int s=0; int p=j-k; if(p>=1)s+=a[p]; p=j+k; if(p<=N)s+=a[p]; if(s)t+=(long long)C[k]*s; }
    int m=(j-1<N-j)?(j-1):(N-j);
    long long form=-4LL*aj*t+4LL*(3*m+N-1);
    printf("j=%d brute=%lld form=%lld t=%lld\n",j,brute,form,t);
  }
  return 0; }
