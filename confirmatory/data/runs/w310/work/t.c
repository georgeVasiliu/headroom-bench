#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#define N 20
static unsigned char L[N][N];
static unsigned long long rs=12345;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int n){ return (int)(rnd()%(unsigned)n); }
static int check(void){ for(int r=0;r<N;r++){int s[N]={0};for(int c=0;c<N;c++){if(L[r][c]>=N||s[L[r][c]]++)return 1;}}
  for(int c=0;c<N;c++){int s[N]={0};for(int r=0;r<N;r++){if(s[L[r][c]]++)return 1;}} return 0;}
int main(){ for(int r=0;r<N;r++)for(int c=0;c<N;c++)L[r][c]=(r+c)%N;
 for(int it=0;it<200000;it++){
  int r1=rndint(N),r2=rndint(N); if(r1==r2)continue;
  int pos[N]; for(int c=0;c<N;c++)pos[L[r1][c]]=c;
  int pi[N]; for(int c=0;c<N;c++)pi[c]=pos[L[r2][c]];
  int seen[N]; memset(seen,0,sizeof(seen)); int cyc[N][N],cl[N],nc=0;
  for(int c=0;c<N;c++) if(!seen[c]){int len=0,x=c;while(!seen[x]){seen[x]=1;cyc[nc][len++]=x;x=pi[x];}cl[nc]=len;nc++;}
  int idx=rndint(nc); if(cl[idx]<3)continue;
  for(int t=0;t<cl[idx];t++){int c=cyc[idx][t];unsigned char tm=L[r1][c];L[r1][c]=L[r2][c];L[r2][c]=tm;}
  if(check()){printf("BROKEN at %d r1=%d r2=%d len=%d\n",it,r1,r2,cl[idx]);return 1;}
 }
 printf("ok\n"); return 0;}
