#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <time.h>
static int P0[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static int nsh=0,shp[8][7][2];
static void normalize(int c[7][2],int out[7][2]){int mx=99,my=99;for(int i=0;i<7;i++){if(c[i][0]<mx)mx=c[i][0];if(c[i][1]<my)my=c[i][1];}for(int i=0;i<7;i++){out[i][0]=c[i][0]-mx;out[i][1]=c[i][1]-my;}for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)if(out[j][0]<out[i][0]||(out[j][0]==out[i][0]&&out[j][1]<out[i][1])){int t=out[i][0];out[i][0]=out[j][0];out[j][0]=t;t=out[i][1];out[i][1]=out[j][1];out[j][1]=t;}}
static int eqs(int a[7][2],int b[7][2]){for(int i=0;i<7;i++)if(a[i][0]!=b[i][0]||a[i][1]!=b[i][1])return 0;return 1;}
static int W,H;
static int occ[10000];
static int pl[20000][7],npl;
static long nodes,cap;
static int sol[400],nsol,found;
static void dfs(int start,int depth){
  if(found)return;
  if(++nodes>cap)return;
  int c=-1;for(int i=start;i<W*H;i++)if(occ[i]<0){c=i;break;}
  if(c<0){found=1;nsol=depth;return;}
  for(int p=0;p<npl;p++){
    int ok=0;for(int j=0;j<7;j++)if(pl[p][j]==c){ok=1;break;}
    if(!ok)continue;
    ok=1;for(int j=0;j<7;j++)if(occ[pl[p][j]]>=0){ok=0;break;}
    if(!ok)continue;
    for(int j=0;j<7;j++)occ[pl[p][j]]=depth;
    sol[depth]=p;
    dfs(c+1,depth+1);
    for(int j=0;j<7;j++)occ[pl[p][j]]=-1;
    if(found||nodes>cap)return;
  }
}
int main(){
  int c[7][2];for(int i=0;i<7;i++){c[i][0]=P0[i][0];c[i][1]=P0[i][1];}
  for(int r=0;r<4;r++){
    if(r){int t[7][2];for(int i=0;i<7;i++){t[i][0]=c[i][1];t[i][1]=-c[i][0];}for(int i=0;i<7;i++){c[i][0]=t[i][0];c[i][1]=t[i][1];}}
    int out[7][2];normalize(c,out);int d=0;for(int s=0;s<nsh;s++)if(eqs(shp[s],out))d=1;if(!d){memcpy(shp[nsh],out,sizeof out);nsh++;}
    int m[7][2];for(int i=0;i<7;i++){m[i][0]=-c[i][0];m[i][1]=c[i][1];}
    normalize(m,out);d=0;for(int s=0;s<nsh;s++)if(eqs(shp[s],out))d=1;if(!d){memcpy(shp[nsh],out,sizeof out);nsh++;}
  }
  int sizes[][2]={{14,4},{4,14},{14,8},{8,14},{14,12},{12,14},{14,14},{14,16},{16,14},{14,20},{20,14},{21,14},{14,21},{28,14},{14,28},{21,21},{28,28},{7,7},{7,4}};
  for(int si=0;si<(int)(sizeof(sizes)/sizeof(sizes[0]));si++){
    W=sizes[si][0];H=sizes[si][1];
    if((W*H)%7)continue;
    npl=0;
    for(int s=0;s<nsh;s++)for(int dx=0;dx<W;dx++)for(int dy=0;dy<H;dy++){
      int m=0;
      for(int i=0;i<7;i++){int x=(shp[s][i][0]+dx)%W,y=(shp[s][i][1]+dy)%H;int cc=y*W+x;if(m>>cc&1){m=-1;break;}m|=1<<cc;}
      if(m<0)continue;
      int dup=0;for(int p=0;p<npl;p++){int same=1;for(int j=0;j<7;j++){int x=(shp[s][j][0]+dx)%W,y=(shp[s][j][1]+dy)%H;int cc=y*W+x;int f=0;for(int t=0;t<7;t++)if(pl[p][t]==cc){f=1;break;}if(!f){same=0;break;}}if(same){dup=1;break;}}
      if(dup)continue;
      for(int i=0;i<7;i++){int x=(shp[s][i][0]+dx)%W,y=(shp[s][i][1]+dy)%H;pl[npl][i]=y*W+x;}
      npl++;
    }
    for(int i=0;i<W*H;i++)occ[i]=-1;
    nodes=0;cap=3000000;found=0;
    dfs(0,0);
    printf("%dx%d npl=%d nodes=%ld %s\n",W,H,npl,nodes,found?"TILING":"no");fflush(stdout);
  }
  return 0;
}
