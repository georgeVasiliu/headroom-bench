#include <stdio.h>
#include <stdlib.h>
#define N 178
static int a[N],C[N];
static long long compute(void){ long long e=0; for(int k=1;k<N;k++){int c=0; for(int i=0;i+k<N;i++) c+=a[i]*a[i+k]; C[k]=c; e+=(long long)c*c;} return e; }
int main(){
  srand(5);
  for(int i=0;i<N;i++) a[i]=(rand()&1)?1:-1;
  long long E=compute();
  for(int i=0;i<4;i++){
    long long S=0, m=0;
    for(int k=1;k<N;k++){int s=0; if(i+k<N)s+=a[i+k]; if(i-k>=0)s+=a[i-k]; S+= (long long)C[k]*s; if(s) m++;}
    // direct flip-recompute
    a[i]=-a[i]; long long E2=compute(); a[i]=-a[i]; compute();
    printf("i=%d S=%lld m=%lld pred=%lld actual=%lld\n",i,S,m,-4LL*a[i]*S+16*m,E2-E);
  }
  return 0;
}
