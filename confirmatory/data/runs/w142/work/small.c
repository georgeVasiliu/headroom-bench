#include <stdio.h>
#include <string.h>
int n, L[10][10], best=0;
int cnt(){int c=0;for(int r1=0;r1<n;r1++)for(int r2=r1+1;r2<n;r2++)for(int c1=0;c1<n;c1++)for(int c2=c1+1;c2<n;c2++)if(L[r1][c1]==L[r2][c2]&&L[r1][c2]==L[r2][c1])c++;return c;}
int colused[10][10];
void rec(int pos){
  if(pos==n*n){int c=cnt(); if(c>best){best=c;} return;}
  int r=pos/n,cc=pos%n;
  for(int v=0;v<n;v++){
    if(colused[cc][v])continue;
    int ok=1;for(int j=0;j<cc;j++)if(L[r][j]==v){ok=0;break;}
    if(!ok)continue;
    L[r][cc]=v;colused[cc][v]=1;
    rec(pos+1);
    colused[cc][v]=0;
  }
}
int main(int argc,char**argv){
  n=atoi(argv[1]);
  memset(colused,0,sizeof colused);
  rec(0);
  printf("n=%d max=%d\n",n,best);
  return 0;
}
