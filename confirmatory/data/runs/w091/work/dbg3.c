#include <stdio.h>
#include <stdlib.h>
#define N 178
static int a[N+2],C[N+2],C2[N+2];
static void computeC(int*out){ for(int k=1;k<N;k++){ int s=0; for(int i=1;i<=N-k;i++) s+=a[i]*a[i+k]; out[k]=s; } }
static long long en(int*cc){ long long e=0; for(int k=1;k<N;k++) e+=(long long)cc[k]*cc[k]; return e; }
int main(){ srand(11); for(int i=1;i<=N;i++) a[i]=(rand()&1)?1:-1; computeC(C);
 for(int j=1;j<=N;j++){ a[j]=-a[j]; computeC(C2); a[j]=-a[j]; long long brute=en(C2)-en(C);
  int aj=a[j]; long long t=0;
  for(int k=1;k<N;k++){ int s=0; int p=j-k; if(p>=1)s+=a[p]; p=j+k; if(p<=N)s+=a[p]; if(s)t+=(long long)s*((long long)s-(long long)aj*C[k]); }
  if(4*t!=brute){printf("BAD j=%d\n",j);return 1;} }
 printf("ALL OK\n"); return 0; }
