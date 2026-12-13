#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int W,H;
int board[64][64];
int P[8][7][2];
int np=0;
int sol[4096][3]; // x,y,orient
int nsol=0;
long long nodes=0;
int lim=100000000;
int orient_cells[8][7][2];
int ocount=8;
void mkp(){
  int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int seen[8][7][2]; int nseen=0;
  int cur[7][2];
  for(int i=0;i<7;i++){cur[i][0]=base[i][0];cur[i][1]=base[i][1];}
  for(int r=0;r<4;r++){
    // rotate: (x,y)->(y,-x)
    for(int i=0;i<7;i++){int a=cur[i][0],b=cur[i][1];cur[i][0]=b;cur[i][1]=-a;}
    for(int m=0;m<2;m++){
      int t[7][2];
      for(int i=0;i<7;i++){t[i][0]= m? -cur[i][0]:cur[i][0]; t[i][1]=cur[i][1];}
      int mx=99,my=99;
      for(int i=0;i<7;i++){if(t[i][0]<mx)mx=t[i][0]; if(t[i][1]<my)my=t[i][1];}
      for(int i=0;i<7;i++){t[i][0]-=mx;t[i][1]-=my;}
      // sort
      for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){if(t[j][0]<t[i][0]||(t[j][0]==t[i][0]&&t[j][1]<t[i][1])){int a=t[i][0],b=t[i][1];t[i][0]=t[j][0];t[i][1]=t[j][1];t[j][0]=a;t[j][1]=b;}}
      int dup=0;
      for(int s=0;s<nseen;s++){int same=1;for(int i=0;i<7;i++)if(seen[s][i][0]!=t[i][0]||seen[s][i][1]!=t[i][1]){same=0;break;} if(same){dup=1;break;}}
      if(!dup){for(int i=0;i<7;i++){seen[nseen][i][0]=t[i][0];seen[nseen][i][1]=t[i][1];}nseen++;}
    }
  }
  ocount=nseen;
  for(int s=0;s<nseen;s++)for(int i=0;i<7;i++){orient_cells[s][i][0]=seen[s][i][0];orient_cells[s][i][1]=seen[s][i][1];}
}
int rec(){
  nodes++;
  if(nodes>lim) return -1;
  int fx=-1,fy=-1;
  for(int y=0;y<H&&fx<0;y++)for(int x=0;x<W;x++) if(!board[y][x]){fx=x;fy=y;break;}
  if(fx<0) return 1;
  for(int o=0;o<ocount;o++){
    // need orientation covering (0,0) relative... try all offsets
    for(int k=0;k<7;k++){
      int ox=fx-orient_cells[o][k][0], oy=fy-orient_cells[o][k][1];
      int ok=1;
      for(int i=0;i<7;i++){
        int x=ox+orient_cells[o][i][0], y=oy+orient_cells[o][i][1];
        if(x<0||y<0||x>=W||y>=H||board[y][x]){ok=0;break;}
      }
      if(!ok)continue;
      for(int i=0;i<7;i++){int x=ox+orient_cells[o][i][0], y=oy+orient_cells[o][i][1];board[y][x]=1;}
      sol[nsol][0]=ox;sol[nsol][1]=oy;sol[nsol][2]=o;nsol++;
      int r=rec();
      if(r!=0) return r;
      nsol--;
      for(int i=0;i<7;i++){int x=ox+orient_cells[o][i][0], y=oy+orient_cells[o][i][1];board[y][x]=0;}
    }
  }
  return 0;
}
int main(int argc,char**argv){
  mkp();
  int w1=atoi(argv[1]),w2=atoi(argv[2]);
  for(W=w1;W<=w2;W++)for(H=w1;H<=w2;H++){
    if((W*H)%7)continue;
    memset(board,0,sizeof(board));nsol=0;nodes=0;
    int r=rec();
    if(r==1){printf("%d x %d : TILEABLE\n",W,H);}
    else printf("%d x %d : %s (nodes %lld)\n",W,H,r==-1?"unknown":"no",nodes);
    fflush(stdout);
  }
  return 0;
}
