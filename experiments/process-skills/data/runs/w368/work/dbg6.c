#include <stdio.h>
#include <string.h>
#define N 178
#define NF 89
static int a[N],C[N];
static long long E;
static void rebuild(void){
  for(int k=1;k<N;k++){int c=0;for(int i=0;i<N-k;i++)c+=a[i]*a[i+k];C[k]=c;}
  E=0; for(int k=1;k<N;k++) E+=(long long)C[k]*C[k];
}
int main(){
  unsigned long long s=12345;
  for(int i=0;i<NF;i++){ s^=s<<13;s^=s>>7;s^=s<<17; a[i]=(s>>20)&1?1:-1; }
  for(int i=0;i<NF;i++) a[176-i]=((i&1)?-a[i]:a[i]);
  a[177]=1; rebuild();
  int i=2,p=i,q=176-i,dk=q-p;
  int ap=a[p],aq=a[q];
  printf("ap=%d aq=%d dk=%d\n",ap,aq,dk);
  for(int k=1;k<=4;k++){
    int s0=0,t0=0;
    if(p-k>=0) s0+=a[p-k]; if(p+k<N) s0+=a[p+k];
    if(q-k>=0) t0+=a[q-k]; if(q+k<N) t0+=a[q+k];
    printf("k=%d s=%d t=%d pred=%d\n",k,s0,t0,C[k]-2*ap*s0-2*aq*t0);
  }
  a[p]=-a[p]; a[q]=-a[q];
  for(int k=1;k<=4;k++){int c=0;for(int j=0;j<N-k;j++)c+=a[j]*a[j+k];printf("actual k=%d %d\n",k,c);}
  return 0;
}
