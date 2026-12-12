#include <stdio.h>
#include <string.h>
int n=6,L[8][8],best=-1; long cnt=0; int bestL[8][8];
void rec(int r,int c){
  if(r==n){ cnt++;
    int s=0;
    for(int r1=0;r1<n;r1++)for(int r2=r1+1;r2<n;r2++)for(int c1=0;c1<n;c1++)for(int c2=c1+1;c2<n;c2++)
      if(L[r1][c1]==L[r2][c2]&&L[r1][c2]==L[r2][c1]) s++;
    if(s>best){best=s;memcpy(bestL,L,sizeof L);}
    return;
  }
  if(c==n){if(r+1<n)L[r+1][0]=r+1;rec(r+1,1);return;}
  if(r==0){ L[r][c]=c; rec(r,c+1); return;} /* first row fixed */
  if(c==0){ L[r][c]=r; rec(r,c+1); return;} /* first col fixed */
  for(int v=0;v<n;v++){
    int ok=1;
    for(int k=0;k<c;k++) if(L[r][k]==v) ok=0;
    for(int k=0;k<r;k++) if(L[k][c]==v) ok=0;
    if(ok){L[r][c]=v; rec(r,c+1);}
  }
}
int main(){ L[0][0]=0; rec(0,0); printf("reduced=%ld best=%d\n",cnt,best);
  for(int i=0;i<n;i++){for(int j=0;j<n;j++)printf("%d ",bestL[i][j]);printf("\n");}
}
