#include <stdio.h>
#include <stdlib.h>
#define N 20
static int a[N+2],C[N],P[2*N+3];
static unsigned rs=7; static inline unsigned rnd(void){rs^=rs<<13;rs^=rs>>17;rs^=rs<<5;return rs;}
static int av(int i){return (i>=1&&i<=N)?a[i]:0;}
static void full(void){
  for(int k=1;k<N;k++){int c=0;for(int i=1;i+k<=N;i++)c+=a[i]*a[i+k];C[k]=c;}
  for(int s=0;s<=2*N+2;s++){int p=0;for(int m=1;m<=N;m++)p+=av(m)*av(s-m);P[s]=p;}
}
int main(){
  for(int i=1;i<=N;i++)a[i]=(rnd()&1)?1:-1;
  full();
  for(int t=0;t<6;t++){
    int q=1+(int)(rnd()%N), i=1+(int)(rnd()%N); if(q==i) i=1+((i)%N);
    long long tot=0; for(int k=1;k<N;k++) tot+=(long long)(av(q+k)+av(q-k))*(av(i+k)+av(i-k));
    int d=q-i; if(d<0)d=-d;
    long long pred = C[d] + P[q+i] - 3LL*a[i]*a[q];
    printf("i=%2d q=%2d  tot=%lld  C_d=%d P(s)=%d aiaq=%d  pred=%lld  diff=%lld\n",i,q,tot,C[d],P[q+i],a[i]*a[q],pred,tot-pred);
  }
  return 0;
}
