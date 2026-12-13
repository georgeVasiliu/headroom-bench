#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static int n;
static int L[8][8];
static int best=0; static int bestL[8][8];
static long long cnt=0;
static int countInter(void){
  int cnt=0;
  static int pos[8][8];
  for(int r=0;r<n;r++) for(int c=0;c<n;c++) pos[r][L[r][c]]=c;
  for(int r1=0;r1<n;r1++) for(int r2=r1+1;r2<n;r2++){
    int cc=0;
    for(int z=0;z<n;z++){ int w=L[r2][pos[r1][z]]; if(w!=z && L[r2][pos[r1][w]]==z) cc++; }
    cnt+=cc/2;
  }
  return cnt;
}
static void bt(int r,int c){
  if(r==n){ cnt++; int v=countInter(); if(v>best){best=v; memcpy(bestL,L,sizeof(L)); fprintf(stderr,"best=%d at cnt=%lld\n",best,cnt);} return; }
  if(c==n){ bt(r+1,0); return; }
  if(r==0){ L[0][c]=c; bt(0,c+1); return; }
  if(c==0){ L[r][0]=r; bt(r,1); return; }
  int used=0;
  for(int j=0;j<c;j++) used|=1<<L[r][j];
  for(int i=0;i<r;i++) used|=1<<L[i][c];
  for(int v=0;v<n;v++) if(!(used>>v&1)){ L[r][c]=v; bt(r,c+1); }
}
int main(int argc,char**argv){
  n=atoi(argv[1]);
  bt(0,0);
  printf("reduced count=%lld best=%d\n",cnt,best);
  for(int r=0;r<n;r++){ for(int c=0;c<n;c++) printf("%d ",bestL[r][c]); printf("\n"); }
  return 0;
}
