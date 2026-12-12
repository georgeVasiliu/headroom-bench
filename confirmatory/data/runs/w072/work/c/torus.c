#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
static int W,H;
static unsigned long long grid[64];
static unsigned long long FULL;
typedef struct { int dx[7], dy[7]; } Pat;
static Pat pat[64]; static int npat;
static int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static long long nodes=0, nodeLimit=20000000LL; static int found=0; static int maxd=0;
static int cmp2(const void*a,const void*b){const int*p=a,*q=b; if(p[0]!=q[0])return p[0]-q[0]; return p[1]-q[1];}
void genPat(){
  int cur2[7][2], tmp[7][2]; int seen[8][7][2]; int nseen=0;
  for(int i=0;i<7;i++){cur2[i][0]=base[i][0];cur2[i][1]=base[i][1];}
  for(int r=0;r<4;r++){
    for(int refl=0;refl<2;refl++){
      int c2[7][2];
      for(int i=0;i<7;i++){ int x=cur2[i][0], y=cur2[i][1]; if(refl) x=-x; c2[i][0]=x;c2[i][1]=y; }
      int mx=1000,my=1000;
      for(int i=0;i<7;i++){ if(c2[i][0]<mx)mx=c2[i][0]; if(c2[i][1]<my)my=c2[i][1]; }
      for(int i=0;i<7;i++){c2[i][0]-=mx;c2[i][1]-=my;}
      qsort(c2,7,sizeof(c2[0]),cmp2);
      int dup=0;
      for(int s=0;s<nseen;s++){ int eq=1; for(int i=0;i<7;i++) if(seen[s][i][0]!=c2[i][0]||seen[s][i][1]!=c2[i][1]){eq=0;break;} if(eq){dup=1;break;} }
      if(!dup){ for(int i=0;i<7;i++){seen[nseen][i][0]=c2[i][0];seen[nseen][i][1]=c2[i][1];} nseen++; }
    }
    for(int i=0;i<7;i++){ tmp[i][0]=cur2[i][1]; tmp[i][1]=-cur2[i][0]; }
    for(int i=0;i<7;i++){ cur2[i][0]=tmp[i][0];cur2[i][1]=tmp[i][1]; }
  }
  npat=0;
  for(int s=0;s<nseen;s++) for(int k=0;k<7;k++){
      int ax=seen[s][k][0], ay=seen[s][k][1]; Pat p; int ok=1;
      for(int i=0;i<7;i++){ p.dx[i]=seen[s][i][0]-ax; p.dy[i]=seen[s][i][1]-ay; }
      for(int q=0;q<npat;q++){ int eq=1; for(int i=0;i<7;i++) if(pat[q].dx[i]!=p.dx[i]||pat[q].dy[i]!=p.dy[i]){eq=0;break;} if(eq){ok=0;break;} }
      if(ok) pat[npat++]=p;
  }
}
static int dfs(int depth){
  if(depth>maxd)maxd=depth;
  if(found)return 1;
  if(++nodes>nodeLimit)return 0;
  int y=-1,x=-1;
  for(int yy=0;yy<H;yy++){ if(grid[yy]!=FULL){y=yy;x=__builtin_ctzll(~grid[yy]);break;} }
  if(y<0){found=1;return 1;}
  for(int p=0;p<npat;p++){
    int ok=1;
    for(int i=0;i<7;i++){ int cx=((x+pat[p].dx[i])%W+W)%W, cy=((y+pat[p].dy[i])%H+H)%H;
      if(grid[cy]>>cx&1ULL){ok=0;break;} }
    if(!ok)continue;
    for(int i=0;i<7;i++){ int cx=((x+pat[p].dx[i])%W+W)%W, cy=((y+pat[p].dy[i])%H+H)%H; grid[cy]|=1ULL<<cx; }
    if(dfs(depth+1))return 1;
    for(int i=0;i<7;i++){ int cx=((x+pat[p].dx[i])%W+W)%W, cy=((y+pat[p].dy[i])%H+H)%H; grid[cy]&=~(1ULL<<cx); }
    if(nodes>nodeLimit)return 0;
  }
  return 0;
}
int main(int argc,char**argv){
  genPat();
  for(int a=3;a<=21;a++)for(int b=a;b<=21;b++){
    if((a*b)%7)continue;
    W=a;H=b;FULL=(1ULL<<W)-1;memset(grid,0,sizeof(grid));nodes=0;found=0;maxd=0;
    int r=dfs(0);
    if(r||nodes<nodeLimit) printf("torus %dx%d: result=%d maxdepth=%d nodes=%lld\n",a,b,r,maxd,nodes);
    else printf("torus %dx%d: unknown (limit) maxdepth=%d\n",a,b,maxd);
    fflush(stdout);
  }
  return 0;
}
