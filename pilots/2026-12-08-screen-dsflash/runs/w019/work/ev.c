#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 20
static int L[N][N];
int count(){
  int tot=0;
  for(int r1=0;r1<N;r1++)for(int r2=r1+1;r2<N;r2++){
    int lo[N*N], hi[N*N]; memset(lo,0,sizeof lo); memset(hi,0,sizeof hi);
    for(int c=0;c<N;c++){int a=L[r1][c],b=L[r2][c]; if(a<b) lo[a*N+b]++; else hi[b*N+a]++;}
    for(int k=0;k<N*N;k++) tot+=lo[k]*hi[k];
  }
  return tot;
}
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"r"); for(int i=0;i<N;i++)for(int j=0;j<N;j++) if(fscanf(f,"%d",&L[i][j])!=1) return 1;
  printf("%d\n",count());
  return 0;
}
