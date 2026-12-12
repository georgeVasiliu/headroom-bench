#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#define MAXW 64
#define MAXH 64
int W,H;
int board[MAXW*MAXH];
int pieces[8][7][2];
int npieces;
int maxpieces;
int solcount;
// simple backtracking: always place piece covering the first empty cell
int occupied[MAXW*MAXH];
int total_cells;
int placements[10000][7];
int nplaced;
long long nodes;
int LIMITNODES;
void build_pieces(void){
  int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int seen[8][7][2]; int ns=0;
  for(int r=0;r<4;r++){
    for(int refl=0;refl<2;refl++){
      int cur[7][2];
      for(int i=0;i<7;i++){
        int x=base[i][0],y=base[i][1];
        for(int k=0;k<r;k++){int t=x;x=y;y=-t;}
        if(refl) x=-x;
        cur[i][0]=x;cur[i][1]=y;
      }
      // normalize
      int mx=100,mny=100;
      for(int i=0;i<7;i++){if(cur[i][0]<mx)mx=cur[i][0];if(cur[i][1]<mny)mny=cur[i][1];}
      int norm[7][2];
      for(int i=0;i<7;i++){norm[i][0]=cur[i][0]-mx;norm[i][1]=cur[i][1]-mny;}
      // sort
      for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){
        if(norm[j][0]<norm[i][0]||(norm[j][0]==norm[i][0]&&norm[j][1]<norm[i][1])){
          int t0=norm[i][0],t1=norm[i][1];norm[i][0]=norm[j][0];norm[i][1]=norm[j][1];norm[j][0]=t0;norm[j][1]=t1;}
      }
      int dup=0;
      for(int s=0;s<ns;s++){
        int same=1;for(int i=0;i<7;i++)if(seen[s][i][0]!=norm[i][0]||seen[s][i][1]!=norm[i][1]){same=0;break;}
        if(same){dup=1;break;}
      }
      if(!dup){memcpy(seen[ns],norm,sizeof(norm));ns++;}
    }
  }
  npieces=ns;
  for(int s=0;s<ns;s++)for(int i=0;i<7;i++){pieces[s][i][0]=seen[s][i][0];pieces[s][i][1]=seen[s][i][1];}
}
int solve(int cell){
  nodes++;
  if(nodes>LIMITNODES) return -1; // abort
  if(nplaced==maxpieces) return 1;
  // find first empty
  while(cell<W*H && occupied[cell]) cell++;
  if(cell>=W*H) return 0;
  int x=cell%W,y=cell/W;
  for(int s=0;s<npieces;s++){
   for(int a=0;a<7;a++){
    int ok=1; int cells[7];
    int ox=pieces[s][a][0], oy=pieces[s][a][1];
    for(int i=0;i<7;i++){
      int nx=x+pieces[s][i][0]-ox, ny=y+pieces[s][i][1]-oy;
      if(nx<0||nx>=W||ny<0||ny>=H||occupied[ny*W+nx]){ok=0;break;}
      cells[i]=ny*W+nx;
    }
    if(!ok)continue;
    for(int i=0;i<7;i++)occupied[cells[i]]=1;
    nplaced++;
    int r=solve(cell+1);
    if(r!=0) return r;
    nplaced--;
    for(int i=0;i<7;i++)occupied[cells[i]]=0;
   }
  }
  return 0;
}
int main(int argc,char**argv){
  build_pieces();
  printf("orientations=%d\n",npieces);
  for(int s=0;s<npieces;s++){printf("shape %d:",s);for(int i=0;i<7;i++)printf(" (%d,%d)",pieces[s][i][0],pieces[s][i][1]);printf("\n");}
  LIMITNODES=20000000;
  for(int w=1;w<=28;w++)for(int h=w;h<=28;h++){
    if((w*h)%7)continue;
    W=w;H=h;
    memset(occupied,0,sizeof(int)*w*h);
    nplaced=0;maxpieces=w*h/7;nodes=0;
    int r=solve(0);
    printf("rect %dx%d cells=%d need=%d -> %s (nodes=%lld)\n",w,h,w*h,maxpieces, r==1?"TILEABLE":(r==-1?"TIMEOUT":"no"),nodes);
    fflush(stdout);
  }
  return 0;
}
