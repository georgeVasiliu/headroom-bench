#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 650
static int C[N][N];
static int x[N], h[N];
static unsigned long long rs=12345;
static inline unsigned long long rnd(void){ rs ^= rs<<13; rs ^= rs>>7; rs ^= rs<<17; return rs;}
static int gcdi(int a,int b){ while(b){int t=a%b;a=b;b=t;} return a; }
int main(){
  for(int i=1;i<=N;i++) for(int j=1;j<=N;j++){ int g=gcdi(i,j), mx=i>j?i:j, c=0; for(int d=1;d<=g;d++) if(g%d==0) c += N/d - mx/d + 1; C[i-1][j-1]=c; }
  for(int i=0;i<N;i++) x[i]=(rnd()&1)?1:-1;
  for(int i=0;i<N;i++){ long long s=0; for(int j=0;j<N;j++) if(j!=i) s+=C[i][j]*x[j]; h[i]=s; }
  for(int it=0;it<3;it++){
    int k=(int)(rnd()%N);
    int xk=x[k];
    for(int j=0;j<N;j++) if(j!=k) h[j]-=2*C[j][k]*xk;
    h[k]=-h[k]; x[k]=-xk;
    int hh[N]; memcpy(hh,h,sizeof h);
    for(int i=0;i<N;i++){ long long s=0; for(int j=0;j<N;j++) if(j!=i) s+=C[i][j]*x[j]; hh[i]=(int)s; }
    for(int i=0;i<N;i++) if(hh[i]!=h[i]) printf("it %d k %d diff idx %d got %d want %d\n",it,k,i,h[i],hh[i]);
  }
  return 0;
}
