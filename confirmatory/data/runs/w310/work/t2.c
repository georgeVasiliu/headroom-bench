#include <stdio.h>
#include <string.h>
#include <math.h>
#define N 20
static unsigned char L[N][N]; static int M[N][N]; static long total;
static unsigned long long rs=999; 
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int n){ return (int)(rnd()%(unsigned)n); }
static int pc(int r1,int r2){int pos[N];for(int c=0;c<N;c++)pos[L[r1][c]]=c;int m=0;for(int c=0;c<N;c++){int p=pos[L[r2][c]];if(p>c&&pos[L[r2][p]]==c)m++;}return m;}
static long fc(void){long t=0;for(int a=0;a<N;a++)for(int b=a+1;b<N;b++){M[a][b]=pc(a,b);t+=M[a][b];}return t;}
int main(){ for(int a=0;a<4;a++)for(int i=0;i<5;i++)for(int b=0;b<4;b++)for(int j=0;j<5;j++)L[a*5+i][b*5+j]=(4*(a^b)+(i+j)%5);
 total=fc(); printf("init %ld\n",total);
 for(int it=0;it<3000;it++){
  int r1=rndint(N),r2=rndint(N); if(r1==r2)continue;
  int pos[N];for(int c=0;c<N;c++)pos[L[r1][c]]=c;
  int pi[N];for(int c=0;c<N;c++)pi[c]=pos[L[r2][c]];
  int seen[N];memset(seen,0,sizeof(seen));int cyc[N][N],cl[N],nc=0;
  for(int c=0;c<N;c++)if(!seen[c]){int len=0,x=c;while(!seen[x]){seen[x]=1;cyc[nc][len++]=x;x=pi[x];}cl[nc]=len;nc++;}
  int idxs[64],nidx=0;for(int i=0;i<nc;i++)if(cl[i]>=3)idxs[nidx++]=i;
  if(!nidx)continue; int ci=idxs[rndint(nidx)];
  int cols[N],ncol=0;for(int t=0;t<cl[ci];t++)cols[ncol++]=cyc[ci][t];
  if(nidx>1&&(rnd()%4)==0){int ci2=idxs[rndint(nidx)];if(ci2!=ci)for(int t=0;t<cl[ci2];t++)cols[ncol++]=cyc[ci2][t];}
  for(int t=0;t<ncol;t++){int c=cols[t];unsigned char tm=L[r1][c];L[r1][c]=L[r2][c];L[r2][c]=tm;}
  long delta=0;
  for(int x=0;x<N;x++){if(x==r1||x==r2)continue;int a=r1<x?r1:x,b=r1<x?x:r1;delta+=pc(a,b)-M[a][b];int a2=r2<x?r2:x,b2=r2<x?x:r2;delta+=pc(a2,b2)-M[a2][b2];}
  for(int x=0;x<N;x++){if(x==r1||x==r2)continue;int a=r1<x?r1:x,b=r1<x?x:r1;M[a][b]=pc(a,b);int a2=r2<x?r2:x,b2=r2<x?x:r2;M[a2][b2]=pc(a2,b2);}
  total+=delta;
  long t2=fc(); if(t2!=total){printf("DRIFT at %d total=%ld real=%ld\n",it,total,t2);return 1;}
 }
 printf("ok %ld\n",total); return 0;}
