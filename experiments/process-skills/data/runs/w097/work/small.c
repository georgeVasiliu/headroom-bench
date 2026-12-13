#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int n;
int L[12][12];
int colUsed[12][12];
int rowUsed[12][12];
long long cntSq=0, best=0;
int bestL[12][12];
void count_inter(){
  long long c=0;
  for(int r1=0;r1<n;r1++)for(int r2=r1+1;r2<n;r2++)
    for(int c1=0;c1<n;c1++)for(int c2=c1+1;c2<n;c2++)
      if(L[r1][c1]==L[r2][c2]&&L[r1][c2]==L[r2][c1]) c++;
  cntSq++;
  if(c>best){best=c; memcpy(bestL,L,sizeof(L));}
}
void fill(int pos){
  if(pos==n*n){ count_inter(); return; }
  int r=pos/n, c=pos%n;
  if(r==0){ // first row identity
    int v=c;
    L[r][c]=v; colUsed[c][v]=1; rowUsed[r][v]=1; fill(pos+1); colUsed[c][v]=0; rowUsed[r][v]=0; return;
  }
  if(c==0){ int v=r; if(rowUsed[r][v]||colUsed[0][v]) return;
    L[r][c]=v; colUsed[0][v]=1; rowUsed[r][v]=1; fill(pos+1); colUsed[0][v]=0; rowUsed[r][v]=0; return; }
  for(int v=0;v<n;v++){
    if(rowUsed[r][v]||colUsed[c][v]) continue;
    L[r][c]=v; colUsed[c][v]=1; rowUsed[r][v]=1; fill(pos+1); colUsed[c][v]=0; rowUsed[r][v]=0;
  }
}
int main(int argc,char**argv){
  n=atoi(argv[1]);
  memset(colUsed,0,sizeof(colUsed)); memset(rowUsed,0,sizeof(rowUsed));
  fill(0);
  printf("n=%d reduced=%lld best=%lld\n",n,cntSq,best);
  for(int i=0;i<n;i++){for(int j=0;j<n;j++)printf("%d ",bestL[i][j]);printf("\n");}
  return 0;
}
