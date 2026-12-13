#include <stdio.h>
#include <stdlib.h>
#define MAXN 200
#define SZ (3*MAXN+8)
static int N=178; static int A[SZ], C[MAXN], sv[MAXN], qv[MAXN]; static long long E;
#define GB(i) (A[N+(i)])
static void recompute(void){int k,i;for(k=1;k<N;k++){int c=0;for(i=1;i+k<=N;i++)c+=GB(i)*GB(i+k);C[k]=c;}E=0;for(k=1;k<N;k++)E+=(long long)C[k]*C[k];}
static void fullscan(void){int j,k;for(j=1;j<=N;j++){sv[j]=0;qv[j]=0;}
 for(k=1;k<N;k++){int c=C[k];const int*up=A+N+k;const int*dn=A+N-k;for(j=1;j<=N;j++){sv[j]+=c*(up[j]+dn[j]);qv[j]+=up[j]*dn[j];}}}
int main(){srand(5);int bad=0;
 for(int rep=0;rep<20;rep++){
  for(int i=1;i<=N;i++)A[N+i]=(rand()&1)?1:-1;
  recompute();fullscan();
  for(int j=1;j<=N;j++){
    long long pred=-4LL*GB(j)*sv[j]+4LL*(N-1)+8LL*qv[j];
    long long e0=E;
    // flip
    int ai=GB(j); for(int k=1;k<N;k++){int d=-2*ai*(A[N+j+k]+A[N+j-k]);E+=2LL*C[k]*d+(long long)d*d;C[k]+=d;} A[N+j]=-ai;
    long long act=E-e0;
    if(act!=pred){bad++;if(bad<4)printf("j=%d pred=%lld act=%lld\n",j,pred,act);}
    A[N+j]=ai; recompute(); // restore (flip back)
  }
 }
 printf("bad=%d\n",bad);return 0;}
