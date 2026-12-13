#include <stdio.h>
#include <string.h>
int N; int L[32][32];
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"r"); N=atoi(argv[2]);
  for(int r=0;r<N;r++)for(int c=0;c<N;c++)fscanf(f,"%d",&L[r][c]);
  int tot=0; int hist[33]; memset(hist,0,sizeof hist);
  for(int r=0;r<N;r++)for(int s=r+1;s<N;s++){
    int pos[32]; for(int c=0;c<N;c++)pos[L[s][c]]=c;
    int c2=0; for(int c=0;c<N;c++){int t=pos[L[r][c]]; if(t>c&&pos[L[r][t]]==c)c2++;}
    hist[c2]++; tot+=c2;
  }
  printf("total %d\nhist:",tot);
  for(int i=0;i<=N/2;i++) if(hist[i]) printf(" %d:%d",i,hist[i]);
  printf("\n");
  return 0;
}
