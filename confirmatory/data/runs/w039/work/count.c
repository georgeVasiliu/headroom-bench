#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 20
int L[N][N];
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"r");
  for(int i=0;i<N;i++)for(int j=0;j<N;j++)if(fscanf(f,"%d",&L[i][j])!=1)return 1;
  fclose(f);
  // validate
  for(int i=0;i<N;i++){int s=0;for(int j=0;j<N;j++)s|=1<<L[i][j];if(s!=0xFFFFF){printf("BADROW %d\n",i);return 2;}}
  for(int j=0;j<N;j++){int s=0;for(int i=0;i<N;i++)s|=1<<L[i][j];if(s!=0xFFFFF){printf("BADCOL %d\n",j);return 2;}}
  long long cnt=0;
  // for each row pair, count 2-cycles of sigma: pos[r][sym]=col
  static int pos[N][N];
  for(int r=0;r<N;r++)for(int c=0;c<N;c++)pos[r][L[r][c]]=c;
  for(int r1=0;r1<N;r1++)for(int r2=r1+1;r2<N;r2++){
    // sigma maps symbol x -> L[r2][pos[r1][x]]; count 2-cycles
    int vis[N];memset(vis,0,sizeof vis);int cnt2=0;
    for(int x=0;x<N;x++){if(!vis[x]){int y=L[r2][pos[r1][x]]; if(y!=x&&L[r2][pos[r1][y]]==x){cnt2++;vis[x]=vis[y]=1;} else vis[x]=1;}}
    cnt+=cnt2;
  }
  printf("%lld\n",cnt);
  return 0;
}
