#include <stdio.h>
#include <stdlib.h>
#ifndef N
#define N 8
#endif
int a[N],C[N],D[2*N-1],P[N];
static void bruteC(void){for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;}}
static void bruteD(void){for(int s=0;s<2*N-1;s++){int c=0;for(int i=0;i<N;i++){int j=s-i;if(j>=0&&j<N)c+=a[i]*a[j];}D[s]=c;}}
int main(void){
  srand(3);
  for(int i=0;i<N;i++)a[i]=(rand()&1)?1:-1;
  bruteC();bruteD();
  int m=N/2; int am=a[m];
  for(int j=0;j<N;j++){
    long long T=0,B=0,Cc=0;
    for(int k=1;k<N;k++){
      int sk=0; if(m-k>=0)sk+=a[m-k]; if(m+k<N)sk+=a[m+k];
      int sj=0; if(j-k>=0)sj+=a[j-k]; if(j+k<N)sj+=a[j+k];
      T += (long long)sk*sj;
      if(j-k==m) B += C[k];
      if(j+k==m) B += C[k];
      if(j-k==m) Cc += sk;
      if(j+k==m) Cc += sk;
    }
    int a2mj=(2*m-j>=0&&2*m-j<N)?a[2*m-j]:0;
    long long Tf = (j==m)?0: 2LL*C[abs(j-m)]+2LL*D[m+j]-2LL*am*a[j];
    printf("j=%d T=%lld Tf=%lld | B=%lld Bf=%lld | C=%lld Cf=%lld\n",j,T,Tf,B,(j==m)?0:2LL*C[abs(j-m)],Cc,2LL*(a[j]+a2mj));
  }
}
