#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#define N 178
static int a[N+2],C[N];
static long long energy(int *s,int n){ long long e=0; for(int k=1;k<n;k++){int c=0;for(int i=0;i+k<n;i++)c+=s[i]*s[i+k];e+=(long long)c*c;} return e; }
int main(){
  /* Legendre seq for p=179 */
  int p=179; int L[179];
  /* check prime */
  for(int d=2;d*d<=p;d++) if(p%d==0){printf("not prime\n");return 1;}
  L[0]=1;
  for(int i=1;i<p;i++){ int q=1; for(int j=0;j<(p-1)/2;j++) q=q*i%p; L[i]=(q==1)?1:-1; }
  /* all length-178 windows of the cyclic sequence */
  long long best=1LL<<60; int bo=0;
  int s[N];
  for(int off=0;off<p;off++){
    for(int i=0;i<N;i++) s[i]=L[(off+i)%p];
    long long e=energy(s,N);
    if(e<best){best=e;bo=off;}
  }
  printf("Legendre p=179 best length-178 window: E=%lld (MF=%.2f)\n",best, N*N/(2.0*best));
  return 0;
}
