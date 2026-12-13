#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* enumerate all reduced Latin squares of order n, report max intercalate count */
#ifndef NN
#define NN 6
#endif
#define N NN

static int L[N][N];
static long cnt=0, maxint_=-1;
static int bestL[N][N];
static int rowhas[N][N], colhas[N][N];

static int countint(void){
  int t=0;
  for(int r1=0;r1<N;r1++)for(int r2=r1+1;r2<N;r2++)
    for(int c1=0;c1<N;c1++)for(int c2=c1+1;c2<N;c2++)
      if(L[r1][c1]==L[r2][c2] && L[r1][c2]==L[r2][c1]) t++;
  return t;
}

static void rec(int pos){
  if(pos==N*N){
    cnt++;
    int v=countint();
    if(v>maxint_){ maxint_=v; memcpy(bestL,L,sizeof L);
      printf("new max %d (square #%ld)\n",v,cnt); fflush(stdout);
      FILE*f=fopen("smallbest.txt","w");
      for(int r=0;r<N;r++){for(int c=0;c<N;c++)fprintf(f,"%d%c",L[r][c],c==N-1?'\n':' ');}
      fclose(f);
    }
    return;
  }
  int r=pos/N, c=pos%N;
  if(r==0){ L[r][c]=c; rowhas[r][c]=1; colhas[c][c]=1; rec(pos+1); rowhas[r][c]=0; colhas[c][c]=0; return; }
  if(c==0){ /* reduced: first column natural */ 
    int v=r; if(rowhas[r][v]||colhas[c][v]) return; 
    L[r][c]=v; rowhas[r][v]=1; colhas[c][v]=1; rec(pos+1); rowhas[r][v]=0; colhas[c][v]=0; return; }
  for(int v=0;v<N;v++){
    if(rowhas[r][v]||colhas[c][v]) continue;
    L[r][c]=v; rowhas[r][v]=1; colhas[c][v]=1; rec(pos+1); rowhas[r][v]=0; colhas[c][v]=0;
  }
}

int main(void){
  memset(rowhas,0,sizeof rowhas); memset(colhas,0,sizeof colhas);
  rec(0);
  printf("n=%d squares=%ld max=%ld\n",N,cnt,maxint_);
  return 0;
}
