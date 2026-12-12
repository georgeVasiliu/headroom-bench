#include <stdio.h>
#include <string.h>
#include <stdlib.h>
// enumerate 8 orientations of piece, tile W x H rectangle exactly
int P[7][2] = {{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
int nshapes=0;
int shp[8][7][2];
int W,H;
int grid[64][64];
int counts[8][7];
int nodes;

void addshape(int cells[7][2]){
  // normalize
  int mx=99,my=99;
  for(int i=0;i<7;i++){ if(cells[i][0]<mx)mx=cells[i][0]; if(cells[i][1]<my)my=cells[i][1]; }
  int c[7][2];
  for(int i=0;i<7;i++){c[i][0]=cells[i][0]-mx;c[i][1]=cells[i][1]-my;}
  // sort
  for(int i=0;i<7;i++)for(int j=i+1;j<7;j++) if(c[j][0]<c[i][0]||(c[j][0]==c[i][0]&&c[j][1]<c[i][1])){int t=c[i][0];c[i][0]=c[j][0];c[j][0]=t;t=c[i][1];c[i][1]=c[j][1];c[j][1]=t;}
  for(int s=0;s<nshapes;s++){
    int same=1; for(int i=0;i<7;i++) if(shp[s][i][0]!=c[i][0]||shp[s][i][1]!=c[i][1]) same=0;
    if(same) return;
  }
  for(int i=0;i<7;i++){shp[nshapes][i][0]=c[i][0];shp[nshapes][i][1]=c[i][1];}
  nshapes++;
}
void gen(){
  int cur[7][2];
  for(int i=0;i<7;i++){cur[i][0]=P[i][0];cur[i][1]=P[i][1];}
  for(int r=0;r<4;r++){
    // rotate (x,y)->(y,-x)
    int nx[7][2];
    for(int i=0;i<7;i++){nx[i][0]=cur[i][1];nx[i][1]=-cur[i][0];}
    for(int i=0;i<7;i++){cur[i][0]=nx[i][0];cur[i][1]=nx[i][1];}
    addshape(cur);
    int mir[7][2];
    for(int i=0;i<7;i++){mir[i][0]=-cur[i][0];mir[i][1]=cur[i][1];}
    addshape(mir);
  }
}
// list placements
int np=0;
int pl[8*64*64][7][2];
int plc[8*64*64]; // shape index
void genplace(){
  np=0;
  for(int s=0;s<nshapes;s++){
    int mw=0,mh=0;
    for(int i=0;i<7;i++){ if(shp[s][i][0]>mw)mw=shp[s][i][0]; if(shp[s][i][1]>mh)mh=shp[s][i][1]; }
    for(int dx=0;dx+ mw<W;dx++)for(int dy=0;dy+mh<H;dy++){
      if(np>=8*64*64){printf("overflow\n");exit(1);}
      for(int i=0;i<7;i++){pl[np][i][0]=shp[s][i][0]+dx;pl[np][i][1]=shp[s][i][1]+dy;}
      plc[np]=s;
      np++;
    }
  }
}
// per-cell list of placements
int cellpl[64][64][200]; int cellpln[64][64];
void buildcells(){
  for(int x=0;x<W;x++)for(int y=0;y<H;y++)cellpln[x][y]=0;
  for(int p=0;p<np;p++){
    for(int i=0;i<7;i++){int x=pl[p][i][0],y=pl[p][i][1]; cellpl[x][y][cellpln[x][y]++]=p;}
  }
}
int sol[400][3];
int nsol;
int order[64*64][2]; int nord;
int dfs(){
  nodes++;
  if(nodes>200000000) return -1;
  // find first empty
  int found=-1;
  for(int k=0;k<nord;k++){int x=order[k][0],y=order[k][1]; if(!grid[x][y]){found=k;break;}}
  if(found<0) return 1;
  int x=order[found][0],y=order[found][1];
  for(int t=0;t<cellpln[x][y];t++){
    int p=cellpl[x][y][t];
    int ok=1;
    for(int i=0;i<7;i++) if(grid[pl[p][i][0]][pl[p][i][1]]){ok=0;break;}
    if(!ok) continue;
    for(int i=0;i<7;i++) grid[pl[p][i][0]][pl[p][i][1]]=1;
    sol[nsol][0]=p; nsol++;
    int r=dfs();
    if(r!=0) return r;
    nsol--;
    for(int i=0;i<7;i++) grid[pl[p][i][0]][pl[p][i][1]]=0;
  }
  return 0;
}
int main(int argc,char**argv){
  gen();
  printf("nshapes=%d\n",nshapes);
  for(int s=0;s<nshapes;s++){printf("s%d:",s);for(int i=0;i<7;i++)printf(" (%d,%d)",shp[s][i][0],shp[s][i][1]);printf("\n");}
  for(int a=1;a<=24;a++){
    for(int b=a;b<=24;b++){
      if((a*b)%7) continue;
      W=a;H=b; if(W>H){int t=W;W=H;H=t;}
      if(W>20||H>50) continue;
      memset(grid,0,sizeof(grid));
      genplace(); buildcells();
      nord=0;
      for(int y=0;y<H;y++)for(int x=0;x<W;x++){order[nord][0]=x;order[nord][1]=y;nord++;}
      nsol=0;nodes=0;
      int r=dfs();
      printf("%dx%d: %s nodes=%d\n",a,b, r==1?"TILEABLE":(r==0?"NO":"LIMIT"),nodes);
      fflush(stdout);
    }
  }
  return 0;
}
