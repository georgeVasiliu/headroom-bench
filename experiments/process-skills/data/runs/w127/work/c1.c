#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 20
int L[N][N];
int cnt;
void count(){
  cnt=0;
  for(int r1=0;r1<N;r1++)for(int r2=r1+1;r2<N;r2++){
    // permutation p on symbols: p(L[r1][c])=L[r2][c]; count 2-cycles
    int p[N]; for(int c=0;c<N;c++) p[L[r1][c]]=L[r2][c];
    int seen[N]; memset(seen,0,N*sizeof(int));
    int tc=0;
    for(int x=0;x<N;x++) if(!seen[x]){int len=0,y=x;while(!seen[y]){seen[y]=1;y=p[y];len++;} if(len==2)tc++;}
    cnt+=tc;
  }
}
void check(){
  for(int r=0;r<N;r++){int s[N]={0};for(int c=0;c<N;c++)s[L[r][c]]++;for(int x=0;x<N;x++)if(s[x]!=1){printf("BAD ROW %d\n",r);return;}}
  for(int c=0;c<N;c++){int s[N]={0};for(int r=0;r<N;r++)s[L[r][c]]++;for(int x=0;x<N;x++)if(s[x]!=1){printf("BAD COL %d\n",c);return;}}
}
void print(){for(int r=0;r<N;r++){for(int c=0;c<N;c++)printf(c?" %d":"%d",L[r][c]);printf("\n");}}
int main(){
  // D_10 : r^i (0..9), r^i s (10..19)
  for(int x=0;x<N;x++)for(int y=0;y<N;y++){
    int i=x%10, ix=x>=10, j=y%10, jy=y>=10, res;
    if(!ix&&!jy) res=(i+j)%10;
    else if(!ix&&jy) res=((i-j)%10+10)%10+10;
    else if(ix&&!jy) res=((i-j)%10+10)%10+10;
    else res=(i-j+10)%10;
    L[x][y]=res;
  }
  check(); count(); printf("D10: %d\n",cnt);
  // k=2 construction
  for(int a=0;a<2;a++)for(int i=0;i<10;i++)for(int b=0;b<2;b++)for(int j=0;j<10;j++){
    int g = (a==b)? ((i+j)%10) : ((i-j+10)%10);
    L[a*10+i][b*10+j] = (a^b)*10 + g;
  }
  check(); count(); printf("k2: %d\n",cnt);
  print();
  return 0;
}
