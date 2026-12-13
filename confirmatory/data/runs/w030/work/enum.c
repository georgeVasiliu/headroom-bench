#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define MAXN 12
static int n, L[MAXN][MAXN];
static int rowmask[MAXN], colmask[MAXN];
static int best=0; static int bestL[MAXN][MAXN]; static long long cntsq=0;
static int inv[MAXN][MAXN];
static int pairt(int r1,int r2){ int c=0; for(int s=0;s<n;s++){ int t2=L[r2][inv[r1][s]]; if(t2>s && L[r2][inv[r1][t2]]==s) c++; } return c; }
static void evaluate(){ long long t=0; for(int r=0;r<n;r++)for(int s=0;s<n;s++) inv[r][L[r][s]]=s; for(int r1=0;r1<n;r1++)for(int r2=r1+1;r2<n;r2++) t+=pairt(r1,r2); cntsq++; if(t>best){best=t; memcpy(bestL,L,sizeof(L));} }
static void rec(int r,int c){
  if(r==n){ evaluate(); return; }
  if(c==n){ rec(r+1,1); return; }
  for(int v=0;v<n;v++){ if((rowmask[r]>>v&1)||(colmask[c]>>v&1)) continue;
    L[r][c]=v; rowmask[r]|=1<<v; colmask[c]|=1<<v; rec(r,c+1); rowmask[r]&=~(1<<v); colmask[c]&=~(1<<v); }
}
int main(int argc,char**argv){ n=atoi(argv[1]);
  for(int c=0;c<n;c++){ L[0][c]=c; rowmask[0]|=1<<c; colmask[c]|=1<<c; }
  for(int r=1;r<n;r++){ L[r][0]=r; rowmask[r]|=1<<r; colmask[0]|=1<<r; }
  rec(1,1);
  printf("n=%d squares=%lld best=%d\n",n,cntsq,best);
  for(int r=0;r<n;r++){ for(int c=0;c<n;c++) printf("%d ",bestL[r][c]); printf("\n"); }
  return 0;}
