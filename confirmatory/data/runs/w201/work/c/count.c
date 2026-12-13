#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 20
int L[N][N];
int count_all(void){
  int tot=0; static int sig[N];
  for(int r1=0;r1<N;r1++)for(int r2=r1+1;r2<N;r2++){
    for(int c=0;c<N;c++) sig[L[r1][c]]=L[r2][c];
    int cnt=0;
    for(int s=0;s<N;s++) if(sig[sig[s]]==s && sig[s]>s) cnt++;
    tot+=cnt;
  }
  return tot;
}
void printL(void){for(int i=0;i<N;i++){for(int j=0;j<N;j++)printf("%d%c",L[i][j],j==N-1?'\n':' ');}}
int main(int argc,char**argv){
  // group table from file "gen.txt": lines with 20 ints giving row perms? simpler: read L from file
  FILE*f=fopen(argv[1],"r");
  for(int i=0;i<N;i++)for(int j=0;j<N;j++) if(fscanf(f,"%d",&L[i][j])!=1) return 1;
  fclose(f);
  printf("T=%d\n",count_all());
  return 0;
}
