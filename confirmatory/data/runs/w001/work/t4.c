#include <stdio.h>
#include <stdlib.h>
#define N 650
static int x[N+1], L[N+1];
static int S[N+1][N+1], T[N+1][N+1];
static int *divs[N+1]; static int ndiv[N+1];
static long long E;
static unsigned long long rs=999;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int n){return (int)(rnd()%(unsigned)n);}
static void init_tables(){
  for(int d=1;d<=N;d++){L[d]=N/d; ndiv[d]=0;}
  for(int d=1;d<=N;d++)for(int k=d;k<=N;k+=d)ndiv[k]++;
  for(int k=1;k<=N;k++){divs[k]=malloc(sizeof(int)*ndiv[k]);ndiv[k]=0;}
  for(int d=1;d<=N;d++)for(int k=d;k<=N;k+=d)divs[k][ndiv[k]++]=d;
}
static void rebuild(){E=0;
  for(int d=1;d<=N;d++){int t=0;for(int i=1;i<=L[d];i++){t+=x[i*d];S[d][i]=t;E+=(long long)t*t;}
    int s=0;for(int j=L[d];j>=1;j--){s+=S[d][j];T[d][j]=s;}}}
static inline void apply(int k){int xk=x[k];
  for(int t=0;t<ndiv[k];t++){int d=divs[k][t];int j=k/d;int Ld=L[d];
    for(int q=1;q<=j;q++)T[d][q]-=2*xk*(Ld-j+1);
    for(int q=j+1;q<=Ld;q++)T[d][q]-=2*xk*(Ld-q+1);
    for(int m=j;m<=Ld;m++)S[d][m]-=2*xk;}
  x[k]=-xk;}
int main(){init_tables();
 for(int i=1;i<=N;i++)x[i]=(rnd()&1)?1:-1;
 rebuild();
 for(int it=0;it<300;it++){int k=1+rndi(N);apply(k);
   /* check */
   for(int d=1;d<=N;d++){int t=0;for(int i=1;i<=L[d];i++){t+=x[i*d];if(S[d][i]!=t){printf("S bad it=%d k=%d d=%d i=%d\n",it,k,d,i);return 1;}}
     int s=0;for(int j=L[d];j>=1;j--){s+=S[d][j];if(T[d][j]!=s){printf("T bad it=%d k=%d d=%d j=%d\n",it,k,d,j);return 1;}}}}
 printf("all ok\n");return 0;}
