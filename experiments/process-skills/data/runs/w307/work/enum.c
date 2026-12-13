#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static int n;
static int L[8][8];
static int rowmask[8], colmask[8];
static long best=0, count=0;
static int bestL[8][8];
static int icount(void){
  int r1,r2,c1,c2,t=0;
  for(r1=0;r1<n;r1++) for(r2=r1+1;r2<n;r2++) for(c1=0;c1<n;c1++) for(c2=c1+1;c2<n;c2++)
    if(L[r1][c1]==L[r2][c2] && L[r1][c2]==L[r2][c1]) t++;
  return t;
}
static void rec(int pos){
  if(pos==n*n){ count++; int t=icount(); if(t>best){best=t; memcpy(bestL,L,sizeof(L));} return; }
  int r=pos/n, c=pos%n;
  if(r==0){ L[r][c]=c; rowmask[r]|=1<<c; colmask[c]|=1<<c; rec(pos+1); rowmask[r]&=~(1<<c); colmask[c]&=~(1<<c); return; }
  if(c==0){ L[r][c]=r; if(rowmask[r]&(1<<r)) return; if(colmask[c]&(1<<r)) return;
    rowmask[r]|=1<<r; colmask[c]|=1<<r; rec(pos+1); rowmask[r]&=~(1<<r); colmask[c]&=~(1<<r); return; }
  for(int v=0;v<n;v++){
    if(rowmask[r]&(1<<v)) continue; if(colmask[c]&(1<<v)) continue;
    L[r][c]=v; rowmask[r]|=1<<v; colmask[c]|=1<<v; rec(pos+1); rowmask[r]&=~(1<<v); colmask[c]&=~(1<<v);
  }
}
int main(int argc,char**argv){
  n=atoi(argv[1]);
  memset(rowmask,0,sizeof(rowmask)); memset(colmask,0,sizeof(colmask));
  rec(0);
  printf("n=%d reduced=%ld maxIntercalates=%ld\n",n,count,best);
  for(int r=0;r<n;r++){for(int c=0;c<n;c++) printf("%d ",bestL[r][c]); printf("\n");}
  return 0;
}
