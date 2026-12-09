#include <stdio.h>
#include <stdlib.h>
#define N 650
static int L[N+1], off[N+2];
static int S[4400], SS[4400];
static int x[N+1];
static int divs[N+1][32]; static int nd[N+1];
static int total;
void init_tables(){ int o=0; for(int d=1;d<=N;d++){L[d]=N/d;off[d]=o;o+=L[d];} off[N+1]=o;total=o;
 for(int p=1;p<=N;p++)nd[p]=0; for(int d=1;d<=N;d++)for(int m=d;m<=N;m+=d)divs[m][nd[m]++]=d; }
void build(){ for(int d=1;d<=N;d++){int s=0;for(int m=1;m<=L[d];m++){s+=x[d*m];S[off[d]+m-1]=s;}int ss=0;for(int m=L[d];m>=1;m--){ss+=S[off[d]+m-1];SS[off[d]+m-1]=ss;}} }
void flip(int p){ int xp=x[p]; x[p]=-xp; for(int k=0;k<nd[p];k++){int d=divs[p][k];int m0=p/d;int b=off[d];
  for(int m=m0;m<=L[d];m++) S[b+m-1]-=2*xp; int ss=0; for(int m=L[d];m>=m0;m--){ss+=S[b+m-1];SS[b+m-1]=ss;} } }
int main(){ init_tables(); srand(5); for(int i=1;i<=N;i++)x[i]=(rand()&1)?1:-1; build();
 int S2[4400],SS2[4400];
 for(int it=0;it<500;it++){ int p=1+rand()%N; flip(p);
   memcpy(S2,S,sizeof(S)); memcpy(SS2,SS,sizeof(SS)); build();
   for(int i=0;i<total;i++) if(S[i]!=S2[i]||SS[i]!=SS2[i]){ printf("it %d p=%d idx %d S %d vs %d SS %d vs %d\n",it,p,i,S2[i],S[i],SS2[i],SS[i]); return 1; }
 }
 printf("flip ok\n"); return 0; }
