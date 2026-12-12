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
int W,H; int g[200]; int best;
int npl; int pc[2000][7]; int pcidx[50];
int sol[50];int nsol;
void dfs(int covered,int cnt){
  if(cnt>best){best=cnt;for(int i=0;i<cnt;i++)sol[i]=pcidx[i];nsol=cnt;}
  int c=-1;for(int i=0;i<W*H;i++)if(!g[i]){c=i;break;}
  if(c<0)return;
  if(cnt+ (W*H-covered)/7 <= best) return;
  // leave empty
  g[c]=2; dfs(covered+1,cnt); g[c]=0;
  for(int k=0;k<npl;k++){
    int has=0;for(int t=0;t<7;t++)if(pc[k][t]==c){has=1;break;}
    if(!has)continue;
    int ok=1;for(int t=0;t<7;t++)if(g[pc[k][t]]){ok=0;break;}
    if(!ok)continue;
    for(int t=0;t<7;t++)g[pc[k][t]]=1;
    pcidx[cnt]=k;
    dfs(covered+7,cnt+1);
    for(int t=0;t<7;t++)g[pc[k][t]]=0;
  }
}
int main(int argc,char**argv){
  W=atoi(argv[1]);H=atoi(argv[2]);
  npl=0;
  for(int s=0;s<8;s++)for(int y=0;y<H;y++)for(int x=0;x<W;x++){
    int cells[7],bad=0;
    for(int t=0;t<7;t++){int px=x+SH[s][t][0],py=y+SH[s][t][1];if(px<0||px>=W||py<0||py>=H){bad=1;break;}cells[t]=py*W+px;}
    if(bad)continue;
    for(int i=0;i<7&&!bad;i++)for(int j=i+1;j<7;j++)if(cells[i]==cells[j])bad=1;
    if(bad)continue;
    for(int t=0;t<7;t++)pc[npl][t]=cells[t];
    npl++;
  }
  memset(g,0,sizeof(g));best=0;
  dfs(0,0);
  printf("%dx%d max=%d\n",W,H,best);
  for(int i=0;i<nsol;i++){for(int t=0;t<7;t++)printf("%d %d ",pc[sol[i]][t]%W,pc[sol[i]][t]/W);printf("\n");}
  return 0;
}
