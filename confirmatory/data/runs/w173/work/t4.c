#include <stdio.h>
#define N 20
int L[N][N];
int main(){
  for(int r=0;r<N;r++){int x=r/4,h=r%4;for(int c=0;c<N;c++){int y=c/4,g=c%4;int s=(h==0)?1:-1;int x2=((x+s*y)%5+5)%5;L[r][c]=x2*4+(h^g);}}
  int hist[11]={0}; long tot=0;
  for(int r1=0;r1<N;r1++)for(int r2=r1+1;r2<N;r2++){int cnt=0;
    for(int c1=0;c1<N;c1++)for(int c2=c1+1;c2<N;c2++)if(L[r1][c1]==L[r2][c2]&&L[r1][c2]==L[r2][c1])cnt++;
    hist[cnt]++; tot+=cnt;}
  for(int i=0;i<=10;i++)printf("cnt=%d : %d pairs\n",i,hist[i]);
  printf("tot=%ld\n",tot);
  return 0;
}
