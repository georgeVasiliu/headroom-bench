#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define MAXW 20
#define MAXH 20
static int W,H;
static int offs[8][7][6][2];
static int grid[MAXW*MAXH];
static int lim=3000000; static long nodes;
static int sol[MAXW*MAXH][3]; static int sn;
static int cells[8][7][2]; static int nseen=0;
static void build(void){
  int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int seen[8][7][2]; nseen=0;
  int cur[7][2]; memcpy(cur,P,sizeof P);
  for(int r=0;r<4;r++){
    for(int refl=0;refl<2;refl++){
      int tmp[7][2];
      for(int i=0;i<7;i++){ tmp[i][0]=refl?-cur[i][0]:cur[i][0]; tmp[i][1]=cur[i][1]; }
      int mx=1000,my=1000;
      for(int i=0;i<7;i++){ if(tmp[i][0]<mx)mx=tmp[i][0]; if(tmp[i][1]<my)my=tmp[i][1]; }
      for(int i=0;i<7;i++){ tmp[i][0]-=mx; tmp[i][1]-=my; }
      for(int a=0;a<7;a++)for(int b=a+1;b<7;b++) if(tmp[a][1]>tmp[b][1]||(tmp[a][1]==tmp[b][1]&&tmp[a][0]>tmp[b][0])){int u=tmp[a][0],v=tmp[a][1];tmp[a][0]=tmp[b][0];tmp[a][1]=tmp[b][1];tmp[b][0]=u;tmp[b][1]=v;}
      int dup=0;
      for(int s=0;s<nseen;s++){ int eq=1; for(int i=0;i<7;i++) if(seen[s][i][0]!=tmp[i][0]||seen[s][i][1]!=tmp[i][1]){eq=0;break;} if(eq){dup=1;break;} }
      if(!dup){ memcpy(seen[nseen],tmp,sizeof tmp); nseen++; }
    }
    int nc2[7][2];
    for(int i=0;i<7;i++){ nc2[i][0]=cur[i][1]; nc2[i][1]=-cur[i][0]; }
    memcpy(cur,nc2,sizeof cur);
  }
  for(int o=0;o<nseen;o++) for(int k=0;k<7;k++){
    int t=0;
    for(int j=0;j<7;j++) if(j!=k){ offs[o][k][t][0]=seen[o][j][0]-seen[o][k][0]; offs[o][k][t][1]=seen[o][j][1]-seen[o][k][1]; t++; }
  }
}
static int dfs(void){
  if(nodes++>lim) return -1;
  int i=0; while(i<W*H && grid[i]!=0) i++;
  if(i>=W*H) return 1;
  int x=i%W,y=i/W;
  /* candidates */
  int cand[56][2]; int nc=0;
  for(int o=0;o<8;o++) for(int k=0;k<7;k++){
    int ok=1;
    for(int j=0;j<6;j++){
      int xx=x+offs[o][k][j][0], yy=y+offs[o][k][j][1];
      if(xx<0||xx>=W||yy<0||yy>=H){ok=0;break;}
      if(grid[yy*W+xx]!=0){ok=0;break;}
    }
    if(ok){ cand[nc][0]=o;cand[nc][1]=k;nc++; }
  }
  for(int t=0;t<nc;t++){
    int o=cand[t][0],k=cand[t][1];
    int cl[7]; cl[0]=i;
    for(int j=0;j<6;j++) cl[j+1]=(y+offs[o][k][j][1])*W+(x+offs[o][k][j][0]);
    for(int j=0;j<7;j++) grid[cl[j]]=1;
    int r=dfs();
    if(r==1){ sol[sn][0]=o;sol[sn][1]=k;sol[sn][2]=i; sn++; return 1; }
    for(int j=0;j<7;j++) grid[cl[j]]=0;
    if(r==-1) return -1;
  }
  return 0;
}
int main(int argc,char**argv){
  build();
  int maxw=argc>1?atoi(argv[1]):16;
  for(int w=1;w<=maxw;w++) for(int h=1;h<=maxw;h++){
    if((w*h)%7) continue;
    if(w<3||h<3) continue;
    W=w;H=h; memset(grid,0,sizeof grid); nodes=0; sn=0;
    int r=dfs();
    if(r==1) printf("%dx%d TILEABLE (%d pieces)\n",w,h,sn);
    else if(r==0) printf("%dx%d NO\n",w,h); else if(r==-1) printf("%dx%d unknown(limit)\n",w,h);
    fflush(stdout);
  }
  return 0;
}
