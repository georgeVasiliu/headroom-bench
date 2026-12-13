#include <stdio.h>
#include <stdlib.h>
#define MAXN 200
#define SZ (3*MAXN+8)
static int N=60; static int A[SZ], C[MAXN], sv[MAXN], qv[MAXN], qv2[MAXN]; static long long E;
#define GB(i) (A[N+(i)])
static void recompute(void){int k,i;for(k=1;k<N;k++){int c=0;for(i=1;i+k<=N;i++)c+=GB(i)*GB(i+k);C[k]=c;}E=0;for(k=1;k<N;k++)E+=(long long)C[k]*C[k];}
static void fullscan(void){int j,k;for(j=1;j<=N;j++){sv[j]=0;qv[j]=0;}
 for(k=1;k<N;k++){int c=C[k];const int*up=A+N+k;const int*dn=A+N-k;for(j=1;j<=N;j++){sv[j]+=c*(up[j]+dn[j]);qv[j]+=up[j]*dn[j];}}}
static void flip(int i){int ai=GB(i);int k;long long dE=0;const int*p=A+N+i;
 for(k=1;k<N;k++){int d=-2*ai*(p[k]+p[-k]);dE+=2LL*C[k]*d+(long long)d*d;C[k]+=d;}A[N+i]=-ai;E+=dE;}
int main(){srand(7);int bad=0;
 for(int i=1;i<=N;i++)A[N+i]=(rand()&1)?1:-1;
 recompute();fullscan();
 for(int rep=0;rep<2000;rep++){
   int bj=1+rand()%N; int ai=GB(bj);
   flip(bj);
   int jlo=(bj+1)>>1, jhi=(N+bj)>>1;
   for(int j=jlo;j<=jhi;j++){ if(j==bj)continue; qv[j]-=2*ai*GB(2*j-bj); }
   if(rep%100==99){
     for(int j=1;j<=N;j++) qv2[j]=0;
     for(int k=1;k<N;k++){const int*up=A+N+k;const int*dn=A+N-k;for(int j=1;j<=N;j++) qv2[j]+=up[j]*dn[j];}
     for(int j=1;j<=N;j++) if(qv[j]!=qv2[j]){bad++; if(bad<4)printf("rep %d j %d qv %d vs %d\n",rep,j,qv[j],qv2[j]);}
   }
 }
 printf("bad=%d\n",bad);return 0;}
