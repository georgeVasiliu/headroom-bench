#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static const int SH[8][7][2] = {
 {{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}},
 {{0,0},{0,1},{0,2},{0,3},{1,2},{2,2},{2,3}},
 {{0,0},{0,1},{1,1},{2,0},{2,1},{2,2},{2,3}},
 {{0,0},{0,2},{1,0},{1,1},{1,2},{2,0},{3,0}},
 {{0,0},{0,2},{1,0},{1,1},{1,2},{2,2},{3,2}},
 {{0,0},{1,0},{2,0},{2,1},{2,2},{3,0},{3,2}},
 {{0,2},{0,3},{1,2},{2,0},{2,1},{2,2},{2,3}},
 {{0,2},{1,2},{2,0},{2,1},{2,2},{3,0},{3,2}}
};
int W,H;
int grid[400];
int choice[400];
int nplace;
int pcell[40000][7];
int pidx[40000];
int bestcount;
int found;
int sol[400];
int nsol;
long nodes;

int dfs(int covered,int placed){
  nodes++;
  if(covered==W*H){ found=1; bestcount=placed; nsol=placed; return 1;}
  // find first empty cell
  int c=-1;
  for(int i=0;i<W*H;i++) if(!grid[i]){c=i;break;}
  if(c<0) return 0;
  for(int k=0;k<nplace;k++){
    {int has=0;for(int t=0;t<7;t++) if(pcell[k][t]==c) has=1; if(!has) continue;}
    int ok=1;
    for(int t=0;t<7;t++) if(grid[pcell[k][t]]){ok=0;break;}
    if(!ok) continue;
    for(int t=0;t<7;t++) grid[pcell[k][t]]=1;
    sol[placed]=k;
    if(dfs(covered+7,placed+1)) return 1;
    for(int t=0;t<7;t++) grid[pcell[k][t]]=0;
  }
  return 0;
}

int main(int argc,char**argv){
  int a0=atoi(argv[1]),a1=atoi(argv[2]);
  for(W=a0;W<=a1;W++) for(H=a0;H<=a1;H++){
    if((W*H)%7) continue;
    if(W*H>400) continue;
    memset(grid,0,sizeof(grid));
    nplace=0;
    for(int s=0;s<8;s++) for(int y=0;y<H;y++) for(int x=0;x<W;x++){
      int ok=1; int cells[7];
      for(int t=0;t<7;t++){
        int px=x+SH[s][t][0], py=y+SH[s][t][1];
        if(px<0||px>=W||py<0||py>=H){ok=0;break;}
        cells[t]=py*W+px;
      }
      if(!ok) continue;
      int mn=cells[0];
      for(int t=1;t<7;t++) if(cells[t]<mn) mn=cells[t];
      int dup=0;
      for(int i=0;i<7;i++) for(int j=i+1;j<7;j++) if(cells[i]==cells[j]) dup=1;
      if(dup) continue;
      // canonical dedupe: check for existing identical placement
      int ex=0;
      for(int k=0;k<nplace;k++){
        int same=1; int used[7]={0};
        for(int i=0;i<7&&same;i++){int f=0;for(int j=0;j<7;j++) if(!used[j]&&pcell[k][j]==cells[i]){used[j]=1;f=1;break;} if(!f) same=0;}
        if(same){ex=1;break;}
      }
      if(ex) continue;
      for(int t=0;t<7;t++) pcell[nplace][t]=cells[t];
      pidx[nplace]=mn;
      nplace++;
    }
    found=0;nodes=0;
    dfs(0,0);
    printf("%dx%d: %s nodes=%ld\n",W,H,found?"TILEABLE":"no",nodes);
    fflush(stdout);
  }
  return 0;
}
