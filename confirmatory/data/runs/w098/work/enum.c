#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int n;
int L[16][16];
int rowmask[16], colmask[16];
long long cntsq=0; int bestI=-1; int bestL[16][16];
int trow(int r1,int r2){
  static int pos[16]; int c,d,s=0;
  for(c=0;c<n;c++) pos[L[r1][c]]=c;
  for(c=0;c<n;c++){d=pos[L[r2][c]]; if(d>c && pos[L[r2][d]]==c) s++;}
  return s;
}
int totalI(){int s=0,r1,r2;for(r1=0;r1<n;r1++)for(r2=r1+1;r2<n;r2++)s+=trow(r1,r2);return s;}
void rec(int pos){
  if(pos==n*n){
    cntsq++; int v=totalI();
    if(v>bestI){bestI=v; memcpy(bestL,L,sizeof(L));}
    return;
  }
  int r=pos/n,c=pos%n;
  if(r==0){ L[0][c]=c; colmask[c]|=1<<c; rec(pos+1); colmask[c]&=~(1<<c); return; }
  if(c==0){ L[r][0]=r; rowmask[r]|=1<<r; rec(pos+1); rowmask[r]&=~(1<<r); return; }
  for(int v=0;v<n;v++){
    if((rowmask[r]>>v&1)||(colmask[c]>>v&1)) continue;
    rowmask[r]|=1<<v; colmask[c]|=1<<v; L[r][c]=v;
    rec(pos+1);
    rowmask[r]&=~(1<<v); colmask[c]&=~(1<<v);
  }
}
int main(int argc,char**argv){
  n=atoi(argv[1]);
  memset(rowmask,0,sizeof(rowmask)); memset(colmask,0,sizeof(colmask));
  L[0][0]=0; rowmask[0]=1; colmask[0]=1;
  rec(1);
  printf("n=%d reduced=%lld best=%d\n",n,cntsq,bestI);
  for(int i=0;i<n;i++){for(int j=0;j<n;j++)printf("%d ",bestL[i][j]);printf("\n");}
  return 0;
}
