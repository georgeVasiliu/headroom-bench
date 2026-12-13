#include <stdio.h>
#include <string.h>
int n=6;
int L[8][8];
int usedc[8][8];
long long tot=0; int best=-1; int bestL[8][8];
int cntic(){
  int c=0;
  for(int r=0;r<n;r++)for(int s=r+1;s<n;s++){
    int pos[8]; for(int x=0;x<n;x++)pos[L[s][x]]=x;
    for(int x=0;x<n;x++){int t=pos[L[r][x]]; if(t>x&&pos[L[r][t]]==x)c++;}
  }
  return c;
}
void fillit(int r,int c){
  if(r==n){ tot++; int v=cntic(); if(v>best){best=v; memcpy(bestL,L,sizeof L);} return;}
  if(c==n){ fillit(r+1,0); return; }
  if(c==0){
    int v=r; if(usedc[0][v]) return;
    L[r][0]=v; usedc[0][v]=1; fillit(r,1); usedc[0][v]=0; return;
  }
  for(int v=0;v<n;v++){
    if(usedc[c][v]) continue;
    int dup=0; for(int x=0;x<c;x++) if(L[r][x]==v){dup=1;break;}
    if(dup) continue;
    L[r][c]=v; usedc[c][v]=1;
    fillit(r,c+1);
    usedc[c][v]=0;
  }
}
int main(){
  memset(usedc,0,sizeof usedc);
  for(int c=0;c<n;c++){L[0][c]=c; usedc[c][c]=1;}
  fillit(1,0);
  printf("total reduced %lld best %d\n",tot,best);
  for(int r=0;r<n;r++){for(int c=0;c<n;c++)printf("%d ",bestL[r][c]);printf("\n");}
  return 0;
}
