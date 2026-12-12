#include <stdio.h>
#include <stdlib.h>
#define N 20
int L[N][N];
int pos[N][N]; /* pos[r][sym]=col */
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"r");
  for(int i=0;i<N;i++)for(int j=0;j<N;j++) if(fscanf(f,"%d",&L[i][j])!=1){printf("ERR\n");return 1;}
  fclose(f);
  int cnt=0;
  for(int r=0;r<N;r++)for(int c=0;c<N;c++)pos[r][L[r][c]]=c;
  for(int a=0;a<N;a++)for(int b=a+1;b<N;b++){
    for(int c=0;c<N;c++){
      int d=pos[b][L[a][c]];
      if(d>c && L[b][c]==L[a][d])cnt++;
    }
  }
  printf("%d\n",cnt);
  return 0;
}
