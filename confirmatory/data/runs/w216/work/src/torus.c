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
int W,H; int grid[900];
int nplace; int pcell[20000][7]; int pidx[20000]; long nodes;
int sol[200];
int dfs(int covered,int placed){
  nodes++;
  if(covered==W*H){ printf("  found %d pieces\n",placed); return 1;}
  int c=-1; for(int i=0;i<W*H;i++) if(!grid[i]){c=i;break;}
  // MRV: count candidates, pick cell with fewest
  int bestc=c,bestn=1<<30;
  for(int i=0;i<W*H;i++) if(!grid[i]){
    int n=0;
    for(int k=0;k<nplace;k++){
      int has=0; for(int t=0;t<7;t++) if(pcell[k][t]==i){has=1;break;}
      if(!has) continue;
      int ok=1; for(int t=0;t<7;t++) if(grid[pcell[k][t]]){ok=0;break;}
      if(ok) n++;
    }
    if(n<bestn){bestn=n;bestc=i; if(n==0) break;}
  }
  c=bestc; if(bestn==0) return 0;
  for(int k=0;k<nplace;k++){
    int has=0; for(int t=0;t<7;t++) if(pcell[k][t]==c){has=1;break;}
    if(!has) continue;
    int ok=1; for(int t=0;t<7;t++) if(grid[pcell[k][t]]){ok=0;break;}
    if(!ok) continue;
    for(int t=0;t<7;t++) grid[pcell[k][t]]=1;
    sol[placed]=k;
    if(dfs(covered+7,placed+1)) return 1;
    for(int t=0;t<7;t++) grid[pcell[k][t]]=0;
  }
  return 0;
}
int main(int argc,char**argv){
  int A=atoi(argv[1]),B=atoi(argv[2]);
  for(W=A;W<=A;W++) for(H=1;H<=B;H++){
    if((W*H)%7) continue; if(W*H>800) continue;
    memset(grid,0,sizeof(grid)); nplace=0;
    for(int s=0;s<8;s++) for(int y=0;y<H;y++) for(int x=0;x<W;x++){
      int cells[7],dup=0;
      for(int t=0;t<7;t++){ int px=((x+SH[s][t][0])%W+W)%W, py=((y+SH[s][t][1])%H+H)%H; cells[t]=py*W+px;}
      for(int i=0;i<7&&!dup;i++)for(int j=i+1;j<7;j++) if(cells[i]==cells[j]) dup=1;
      if(dup) continue;
      int sorted[7]; memcpy(sorted,cells,sizeof(sorted));
      for(int i=0;i<7;i++)for(int j=i+1;j<7;j++) if(sorted[j]<sorted[i]){int t2=sorted[i];sorted[i]=sorted[j];sorted[j]=t2;}
      int ex=0;
      for(int k=0;k<nplace&&!ex;k++){int same=1;for(int t=0;t<7;t++) if(pcell[k][t]!=sorted[t]){same=0;break;} if(same) ex=1;}
      if(ex) continue;
      for(int t=0;t<7;t++) pcell[nplace][t]=sorted[t];
      nplace++;
    }
    nodes=0;
    int r=dfs(0,0);
    printf("%dx%d: %s nodes=%ld\n",W,H,r?"TILING":"no",nodes); fflush(stdout);
  }
  return 0;
}
