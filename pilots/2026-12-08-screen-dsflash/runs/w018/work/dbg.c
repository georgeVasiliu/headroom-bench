#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 33
static int p[N];
static unsigned char cnt[32*65];
static int cost;
static inline void addp(int dx,int dy){unsigned char*c=&cnt[(dx-1)*65+dy+32]; if(*c)cost++; (*c)++;}
static inline void remp(int dx,int dy){unsigned char*c=&cnt[(dx-1)*65+dy+32]; if(*c==0){printf("UNDERFLOW dx=%d dy=%d\n",dx,dy);exit(1);} (*c)--; if(*c)cost--;}
static void recompute(void){memset(cnt,0,sizeof cnt);cost=0;for(int i=0;i<N;i++)for(int j=i+1;j<N;j++)addp(j-i,p[j]-p[i]);}
static inline void pair1(int i,int j,int add){int i1=i<j?i:j,j1=i<j?j:i;if(add)addp(j1-i1,p[j1]-p[i1]);else remp(j1-i1,p[j1]-p[i1]);}
static inline void pairs(int a,int b,int add){for(int j=0;j<N;j++)if(j!=a)pair1(a,j,add);for(int j=0;j<N;j++)if(j!=a&&j!=b)pair1(b,j,add);}
int main(){srand(7);for(int i=0;i<N;i++)p[i]=i;for(int i=N-1;i>0;i--){int j=rand()%(i+1);int t=p[i];p[i]=p[j];p[j]=t;}
 recompute(); int cs=cost;
 for(int it=0;it<2000;it++){int a=rand()%N,b=rand()%N;if(a==b)continue;if(a>b){int t=a;a=b;b=t;}
  pairs(a,b,0);int t=p[a];p[a]=p[b];p[b]=t;pairs(a,b,1);
  int c2;int save=cost; { unsigned char bak[32*65]; memcpy(bak,cnt,sizeof cnt); int co=cost; recompute(); c2=cost; memcpy(cnt,bak,sizeof bak); cost=save; }
  if(c2!=cost){printf("MISMATCH it=%d inc=%d rec=%d\n",it,cost,c2);return 1;}
 }
 printf("ok cost=%d\n",cost);return 0;}
