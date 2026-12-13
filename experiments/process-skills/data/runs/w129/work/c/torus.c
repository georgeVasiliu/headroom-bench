#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define MX 40
static int W,H;
static int offs[8][7][6][2];
static int grid[MX*MX];
static long nodes; static long lim=5000000;
static int sol[MX*MX][3]; static int sn;
static void build(void){
  int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int seen[8][7][2]; int nseen=0; int cur[7][2]; memcpy(cur,P,sizeof P);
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
  int i=0; while(i<W*H && grid[i]) i++;
  if(i>=W*H) return 1;
  int x=i%W,y=i/W;
  for(int o=0;o<8;o++) for(int k=0;k<7;k++){
    int cl[7]; cl[0]=i; int ok=1;
    for(int j=0;j<6;j++){
      int xx=((x+offs[o][k][j][0])%W+W)%W, yy=((y+offs[o][k][j][1])%H+H)%H;
      int cc=yy*W+xx;
      if(grid[cc]){ok=0;break;}
      cl[j+1]=cc;
    }
    if(!ok) continue;
    for(int j=0;j<7;j++) grid[cl[j]]=1;
    int r=dfs();
    if(r==1){ sol[sn][0]=o;sol[sn][1]=k;sol[sn][2]=x;sol[sn][3]=y;sn++; return 1; }
    for(int j=0;j<7;j++) grid[cl[j]]=0;
    if(r==-1) return -1;
  }
  return 0;
}
int main(int argc,char**argv){
  build();
  int periods[][2]={{7,7},{7,4},{4,7},{7,3},{7,5},{7,6},{7,8},{7,9},{7,10},{7,11},{7,12},{7,13},{7,14},{14,7},{14,4},{14,3},{14,5},{14,6},{8,7},{9,7},{10,7},{11,7},{12,7},{13,7},{21,4},{21,3},{21,5},{21,6},{28,3},{28,4},{15,7},{16,7},{17,7},{18,7},{19,7},{20,7},{7,15},{7,16},{7,17},{7,18},{7,19},{7,20},{21,7},{7,21}};
  int n=sizeof(periods)/sizeof(periods[0]);
  for(int t=0;t<n;t++){
    W=periods[t][0]; H=periods[t][1];
    if(W>MX||H>MX) continue;
    memset(grid,0,sizeof grid); nodes=0; sn=0;
    int r=dfs();
    if(r==1){ printf("%dx%d TORUS TILEABLE\n",W,H); fflush(stdout); }
    else printf("%dx%d %s\n",W,H,r==-1?"unknown":"NO");
    fflush(stdout);
  }
  return 0;
}
