#include <stdio.h>
#include <stdlib.h>
#include <string.h>
// enumerate all Latin squares of order 5, find max intercalates
int M=5, g[5][5], best=0, nsq=0; int hist[50];
int rowused[5], colused[5][5];
void countit(){
  int c=0;
  for(int r1=0;r1<M;r1++)for(int r2=r1+1;r2<M;r2++)for(int c1=0;c1<M;c1++)for(int c2=c1+1;c2<M;c2++)
    if(g[r1][c1]==g[r2][c2]&&g[r1][c2]==g[r2][c1])c++;
  nsq++; hist[c]++;
  if(c>best)best=c;
}
void rec(int pos){
  if(pos==M*M){countit();return;}
  int r=pos/M,c=pos%M;
  for(int v=0;v<M;v++){
    if(rowused[r]>>v&1)continue;
    if(colused[c][v])continue;
    rowused[r]|=1<<v; colused[c][v]=1; g[r][c]=v;
    rec(pos+1);
    rowused[r]&=~(1<<v); colused[c][v]=0;
  }
}
int main(){
  rec(0);
  printf("num order-5 LS=%d max intercalates=%d\n",nsq,best);
  for(int i=0;i<30;i++) if(hist[i]) printf("  I=%d count=%d\n",i,hist[i]);
  return 0;
}
