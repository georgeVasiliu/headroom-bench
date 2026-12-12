#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static int n;
static int L[16][16];
static int colused[16][16];
static int rowused[16][16];
static int best=0; static long long cnt=0; static int bestL[16][16];
static int pc(int r1,int r2){int p[16],i;for(i=0;i<n;i++)p[L[r1][i]]=L[r2][i];int c=0;for(i=0;i<n;i++){int y=p[i];if(y>i&&p[y]==i)c++;}return c;}
static int total(void){int t=0,r,s;for(r=0;r<n;r++)for(s=r+1;s<n;s++)t+=pc(r,s);return t;}
static void rec(int r,int c){
  if(r==n){cnt++;int t=total();if(t>best){best=t;memcpy(bestL,L,sizeof(L));}return;}
  if(c==n){rec(r+1,1);return;}
  int v;
  for(v=0;v<n;v++){
    if(rowused[r][v]||colused[c][v])continue;
    L[r][c]=v;rowused[r][v]=1;colused[c][v]=1;
    rec(r,c+1);
    rowused[r][v]=0;colused[c][v]=0;
  }
}
int main(int argc,char**argv){
  n=atoi(argv[1]);
  int i;
  for(i=0;i<n;i++){L[0][i]=i;rowused[0][i]=1;colused[i][i]=1;}
  for(i=1;i<n;i++){L[i][0]=i;rowused[i][i]=1;colused[0][i]=1;}
  rec(1,1);
  printf("n=%d reduced=%lld bestN2=%d\n",n,cnt,best);
  return 0;
}
