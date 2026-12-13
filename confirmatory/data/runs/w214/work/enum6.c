#include <stdio.h>
#include <stdlib.h>
#ifndef N
#define N 6
#endif
int L[N][N]; int colmask[N]; int best=0; long cntsq=0; int BL[N][N];
int perm[N];
void rec(int r,int c){
  if(r==N){ cntsq++;
    int i,j,a,b,t=0;
    for(i=0;i<N;i++) for(j=i+1;j<N;j++) for(a=0;a<N;a++) for(b=a+1;b<N;b++)
      if(L[i][a]==L[j][b]&&L[i][b]==L[j][a]) t++;
    if(t>best){best=t; for(i=0;i<N;i++)for(j=0;j<N;j++)BL[i][j]=L[i][j];}
    return; }
  if(c==N){ L[r+1][0]=r+1; colmask[0]|=1<<(r+1); rec(r+1,1); colmask[0]&=~(1<<(r+1)); return; }
  if(r==0){ L[0][c]=c; colmask[c]|=1<<c; rec(0,c+1); colmask[c]&=~(1<<c); return; }
  int used=0; for(int k=0;k<c;k++) used|=1<<L[r][k];
  for(int v=0;v<N;v++){ if(used>>v&1) continue; if(colmask[c]>>v&1) continue;
    L[r][c]=v; colmask[c]|=1<<v; rec(r,c+1); colmask[c]&=~(1<<v); }
}
int main(){ rec(0,0); printf("squares=%ld best=%d\n",cntsq,best);
  for(int i=0;i<N;i++){for(int j=0;j<N;j++)printf("%d ",BL[i][j]);printf("\n");} return 0; }
