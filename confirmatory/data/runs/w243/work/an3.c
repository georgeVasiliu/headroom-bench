#include <stdio.h>
#include <stdlib.h>
int N; int L[32][32];
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"r"); N=atoi(argv[2]);
  for(int r=0;r<N;r++)for(int c=0;c<N;c++)if(fscanf(f,"%d",&L[r][c])!=1)return 1;
  // brute force total
  long bf=0;
  for(int r1=0;r1<N;r1++)for(int r2=r1+1;r2<N;r2++)for(int c1=0;c1<N;c1++)for(int c2=c1+1;c2<N;c2++)
    if(L[r1][c1]==L[r2][c2]&&L[r1][c2]==L[r2][c1])bf++;
  printf("brute total %ld\n",bf);
  // sigma_s inverse: sig[r][sym]=col
  int inv[32][32];
  for(int r=0;r<N;r++)for(int c=0;c<N;c++)inv[r][L[r][c]]=c;
  // tau[r][s][c] = inv[s][L[r][c]]
  printf("tau involution pairs (count):\n");
  int nz=0;
  for(int r=0;r<N;r++)for(int s=r+1;s<N;s++){
    int ok=1;
    for(int c=0;c<N;c++){int t=inv[s][L[r][c]]; if(inv[s][L[r][t]]!=c)ok=0;}
    if(ok)nz++;
  }
  printf("num involution tau pairs: %d\n",nz);
  return 0;
}
