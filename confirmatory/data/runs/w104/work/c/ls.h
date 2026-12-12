#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int N=20;
int I_count(int L[20][20]){
  int tot=0;
  for(int r1=0;r1<N;r1++)for(int r2=r1+1;r2<N;r2++){
    for(int c1=0;c1<N;c1++)for(int c2=c1+1;c2<N;c2++)
      if(L[r1][c1]==L[r2][c2]&&L[r1][c2]==L[r2][c1])tot++;
  }
  return tot;
}
void printL(int L[20][20],const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<N;i++){for(int j=0;j<N;j++)fprintf(f,"%d%c",L[i][j],j==N-1?'\n':' ');}
  fclose(f);
}
