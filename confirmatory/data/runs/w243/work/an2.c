#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int N; int L[32][32];
int pos_[32];
int cntp(int r,int s){int c2=0; for(int c=0;c<N;c++)pos_[L[s][c]]=c; for(int c=0;c<N;c++){int t=pos_[L[r][c]]; if(t>c&&pos_[L[r][t]]==c)c2++;} return c2;}
void tauof(int r,int s,int*tau){for(int c=0;c<N;c++)pos_[L[s][c]]=c; for(int c=0;c<N;c++)tau[c]=pos_[L[r][c]];}
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"r"); N=atoi(argv[2]);
  for(int r=0;r<N;r++)for(int c=0;c<N;c++)if(fscanf(f,"%d",&L[r][c])!=1)return 1;
  printf("zero pairs:\n");
  for(int r=0;r<N;r++)for(int s=r+1;s<N;s++){int v=cntp(r,s); if(v==0)printf("(%d,%d) ",r,s);}
  printf("\n");
  // print tau for a few pairs
  int tau[32];
  for(int i=0;i<3;i++){
    tauof(i,i+1,tau); printf("tau(%d,%d):",i,i+1); for(int c=0;c<N;c++)printf(" %d",tau[c]); printf("\n");
  }
  return 0;
}
