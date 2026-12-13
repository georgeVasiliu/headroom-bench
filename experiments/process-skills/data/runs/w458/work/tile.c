#include <stdio.h>
#include <string.h>
#include <stdlib.h>
int N,M;
int shapes[8][7][2];
int g[64][64];
int sol[2000][7][2]; int nsol;
int nodes; long long nodeLimit;
int found;
// precompute placements per first cell: for cell (x,y) list of placements
int dfs(int x,int y){
  // find first empty cell in row-major from (x,y)
  int cx=-1,cy=-1;
  for(int yy=y;yy<M;yy++){for(int xx=(yy==y?x:0);xx<N;xx++) if(!g[xx][yy]){cx=xx;cy=yy;goto got;}}
  got:
  if(cx<0) return 1;
  if(++nodes>nodeLimit) return 0;
  for(int s=0;s<8;s++){
    // try aligning each of piece's cells to (cx,cy)
    for(int k=0;k<7;k++){
      int ox=cx-shapes[s][k][0], oy=cy-shapes[s][k][1];
      int ok=1;
      for(int i=0;i<7;i++){int px=ox+shapes[s][i][0], py=oy+shapes[s][i][1];
        if(px<0||py<0||px>=N||py>=M||g[px][py]){ok=0;break;}}
      if(!ok) continue;
      for(int i=0;i<7;i++) g[ox+shapes[s][i][0]][oy+shapes[s][i][1]]=1;
      if(dfs(cx,cy)){ return 1;}
      for(int i=0;i<7;i++) g[ox+shapes[s][i][0]][oy+shapes[s][i][1]]=0;
    }
  }
  return 0;
}
int main(int argc,char**argv){
  int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  // generate 8 shapes normalized
  int seen[8][7][2]; int ns=0;
  int cur[7][2]; memcpy(cur,P,sizeof(P));
  for(int r=0;r<4;r++){
    for(int f=0;f<2;f++){
      // shape cur or mirrored
      int t[7][2];
      for(int i=0;i<7;i++){ t[i][0]= f? -cur[i][0]:cur[i][0]; t[i][1]=cur[i][1]; }
      int mx=99,my=99; for(int i=0;i<7;i++){if(t[i][0]<mx)mx=t[i][0]; if(t[i][1]<my)my=t[i][1];}
      for(int i=0;i<7;i++){t[i][0]-=mx;t[i][1]-=my;}
      // sort
      for(int i=0;i<7;i++)for(int j=i+1;j<7;j++) if(t[i][0]>t[j][0]||(t[i][0]==t[j][0]&&t[i][1]>t[j][1])){int a=t[i][0],b=t[i][1];t[i][0]=t[j][0];t[i][1]=t[j][1];t[j][0]=a;t[j][1]=b;}
      int dup=0;
      for(int s=0;s<ns;s++){int same=1;for(int i=0;i<7;i++) if(seen[s][i][0]!=t[i][0]||seen[s][i][1]!=t[i][1]){same=0;break;} if(same)dup=1;}
      if(!dup){ memcpy(seen[ns],t,sizeof(t)); ns++; }
    }
    // rotate cur
    int t2[7][2]; for(int i=0;i<7;i++){t2[i][0]=cur[i][1]; t2[i][1]=-cur[i][0];}
    memcpy(cur,t2,sizeof(t2));
  }
  printf("shapes %d\n",ns);
  for(int s=0;s<ns;s++){for(int i=0;i<7;i++) printf("(%d,%d)",seen[s][i][0],seen[s][i][1]); printf("\n");}
  memcpy(shapes,seen,sizeof(seen));
  nodeLimit=20000000;
  for(int a=2;a<=16;a++)for(int b=a;b<=16;b++){
    if((a*b)%7) continue;
    N=a;M=b; memset(g,0,sizeof(g)); nodes=0;
    int ok=dfs(0,0);
    printf("%dx%d area %d -> %s nodes %d\n",a,b,a*b, ok?"TILEABLE":"no", nodes);
    fflush(stdout);
    if(nodes>nodeLimit) nodeLimit=20000000;
  }
  return 0;
}
