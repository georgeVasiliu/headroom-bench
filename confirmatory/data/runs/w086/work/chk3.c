#include <stdio.h>
#include <stdlib.h>
#define MAXN 200
#define SZ (3*MAXN+8)
static int N, M; static int A[SZ], C[MAXN], sv[MAXN], qv[MAXN], qvA[MAXN]; static long long E;
#define GB(i) (A[N+(i)])
static void recompute(void){int k,i;for(k=1;k<N;k++){int c=0;for(i=1;i+k<=N;i++)c+=GB(i)*GB(i+k);C[k]=c;}E=0;for(k=1;k<N;k++)E+=(long long)C[k]*C[k];}
static void fullscan(void){int j,k;for(j=1;j<=N;j++){sv[j]=0;qv[j]=0;qvA[j]=0;}
 for(k=1;k<N;k++){int c=C[k];const int*up=A+N+k;const int*dn=A+N-k;
  for(j=1;j<=N;j++){sv[j]+=c*(up[j]+dn[j]); qv[j]+=up[j]*dn[j]; qvA[j]+=((k&1)?-1:1)*up[j]*dn[j];}}}
int main(int argc,char**argv){N=atoi(argv[1]);M=N/2;srand(11);int bad=0,oddnz=0;
 for(int rep=0;rep<30;rep++){
  for(int i=1;i<=M;i++){int b=(rand()&1)?1:-1; A[N+i]=b; A[N+N+1-i]=((i&1)?b:-b);}
  recompute();fullscan();
  for(int k=1;k<N;k+=2) if(C[k]!=0) oddnz++;
  for(int i=1;i<=M;i++){
    int j=N+1-i;
    long long Ai=-((N-i)&1), Bi=-((i-1)&1);
    long long dEi=-4LL*GB(i)*sv[i]+4LL*(N-1)+8LL*qv[i];
    long long altc=(Ai+Bi+2LL*qvA[i])/4;
    long long pred=2*dEi+32*altc;
    long long e0=E;
    {int ai=GB(i),aj=GB(j);int k;
     for(k=1;k<N;k++){int d=-2*ai*(A[N+i+k]+A[N+i-k]);E+=2LL*C[k]*d+(long long)d*d;C[k]+=d;} A[N+i]=-ai;
     for(k=1;k<N;k++){int d=-2*aj*(A[N+j+k]+A[N+j-k]);E+=2LL*C[k]*d+(long long)d*d;C[k]+=d;} A[N+j]=-aj;}
    long long act=E-e0;
    if(act!=pred){bad++;if(bad<4)printf("i=%d pred=%lld act=%lld\n",i,pred,act);}
    A[N+i]=-GB(i);A[N+j]=-GB(j);recompute();
  }
 }
 printf("bad=%d oddCnonzero=%d\n",bad,oddnz);return 0;}
