#include <stdio.h>
#include <stdlib.h>
#define N 178
static int a[N],C[N],P[N],mtab[N];
static long long compute(void){ long long e=0; for(int k=1;k<N;k++){int c=0; for(int i=0;i+k<N;i++) c+=a[i]*a[i+k]; C[k]=c; e+=(long long)c*c;} return e; }
int main(){
  srand(5);
  for(int i=0;i<N;i++) a[i]=(rand()&1)?1:-1;
  long long E=compute();
  for(int i=0;i<N;i++) mtab[i]= (i>N-1-i? i: N-1-i);
  for(int j=0;j<N;j++){int s=0; for(int d=1;d<=j;d++) s+=C[d]*a[j-d]; for(int d=1;j+d<N;d++) s+=C[d]*a[j+d]; P[j]=s;}
  for(int i=0;i<N;i++){
    // direct
    long long dE=0; int ai=a[i];
    for(int k=1;k<N;k++){int s=0; if(i+k<N)s+=a[i+k]; if(i-k>=0)s+=a[i-k]; int d=-2*ai*s; dE+=2LL*C[k]*d+(long long)d*d;}
    long long f=-4LL*a[i]*P[i]+16LL*mtab[i];
    if(dE!=f) printf("mismatch i=%d direct=%lld formula=%lld\n",i,dE,f);
  }
  printf("E=%lld done\n",E);
  return 0;
}
