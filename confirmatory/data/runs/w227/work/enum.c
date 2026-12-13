#include <stdio.h>
#include <stdlib.h>
#define MAXN 8
int N;
int L[MAXN][MAXN];
int colused[MAXN][MAXN];
int rowused[MAXN][MAXN];
int best=0; long count=0; int bestL[MAXN][MAXN];
int score(){
  int cnt=0;
  for(int r1=0;r1<N;r1++)for(int r2=r1+1;r2<N;r2++)
    for(int c1=0;c1<N;c1++)for(int c2=c1+1;c2<N;c2++)
      if(L[r1][c1]==L[r2][c2]&&L[r1][c2]==L[r2][c1])cnt++;
  return cnt;
}
void rec(int r){
  if(r==N){count++;int s=score();if(s>best){best=s;
      for(int i=0;i<N;i++)for(int j=0;j<N;j++)bestL[i][j]=L[i][j];
      printf("n=%d best=%d (cnt %ld)\n",N,best,count);fflush(stdout);}
    return;}
  fillrow(r,0);
}
void fillrow(int r,int c);
void fillrow(int r,int c){
  if(c==N){rec(r+1);return;}
  for(int s=0;s<N;s++){
    if(rowused[r][s]||colused[c][s])continue;
    if(c==0&&s!=r)continue;
    L[r][c]=s;rowused[r][s]=1;colused[c][s]=1;
    fillrow(r,c+1);
    rowused[r][s]=0;colused[c][s]=0;
  }
}
int main(int argc,char**argv){
  N=atoi(argv[1]);
  for(int i=0;i<N;i++)for(int j=0;j<N;j++){colused[i][j]=0;rowused[i][j]=0;}
  fillrow(0,0);
  printf("n=%d total reduced=%ld max=%d\n",N,count,best);
  for(int i=0;i<N;i++){for(int j=0;j<N;j++)printf(j?" %d":"%d",bestL[i][j]);printf("\n");}
  return 0;
}
