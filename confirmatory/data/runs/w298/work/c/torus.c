#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int W,H;
int board[64][64];
int O[8][7][2]; int oc;
long long nodes=0;
void mkp(){
  int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int seen[8][7][2]; int ns=0; int cur[7][2];
  for(int i=0;i<7;i++){cur[i][0]=base[i][0];cur[i][1]=base[i][1];}
  for(int r=0;r<4;r++){
    for(int i=0;i<7;i++){int a=cur[i][0],b=cur[i][1];cur[i][0]=b;cur[i][1]=-a;}
    for(int m=0;m<2;m++){
      int t[7][2];
      for(int i=0;i<7;i++){t[i][0]=m?-cur[i][0]:cur[i][0];t[i][1]=cur[i][1];}
      int mx=99,my=99;
      for(int i=0;i<7;i++){if(t[i][0]<mx)mx=t[i][0];if(t[i][1]<my)my=t[i][1];}
      for(int i=0;i<7;i++){t[i][0]-=mx;t[i][1]-=my;}
      for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)if(t[j][0]<t[i][0]||(t[j][0]==t[i][0]&&t[j][1]<t[i][1])){int a=t[i][0],b=t[i][1];t[i][0]=t[j][0];t[i][1]=t[j][1];t[j][0]=a;t[j][1]=b;}
      int dup=0;
      for(int s=0;s<ns;s++){int same=1;for(int i=0;i<7;i++)if(seen[s][i][0]!=t[i][0]||seen[s][i][1]!=t[i][1]){same=0;break;}if(same){dup=1;break;}}
      if(!dup){for(int i=0;i<7;i++){seen[ns][i][0]=t[i][0];seen[ns][i][1]=t[i][1];}ns++;}
    }
  }
  oc=ns; for(int s=0;s<ns;s++)for(int i=0;i<7;i++){O[s][i][0]=seen[s][i][0];O[s][i][1]=seen[s][i][1];}
}
int rec(){
  nodes++;
  if(nodes>50000000) return -1;
  int fx=-1,fy=-1;
  for(int y=0;y<H&&fx<0;y++)for(int x=0;x<W;x++) if(!board[y][x]){fx=x;fy=y;break;}
  if(fx<0) return 1;
  for(int o=0;o<oc;o++)for(int k=0;k<7;k++){
    int ox=fx-O[o][k][0], oy=fy-O[o][k][1];
    int ok=1; int cx[7],cy[7];
    for(int j=0;j<7;j++){
      int x=((ox+O[o][j][0])%W+W)%W, y=((oy+O[o][j][1])%H+H)%H;
      if(board[y][x]){ok=0;break;}
      cx[j]=x;cy[j]=y;
    }
    if(!ok)continue;
    for(int j=0;j<7;j++)board[cy[j]][cx[j]]=1;
    int r=rec();
    if(r)return r;
    for(int j=0;j<7;j++)board[cy[j]][cx[j]]=0;
  }
  return 0;
}
int main(int argc,char**argv){
  mkp();
  int a=atoi(argv[1]),b=atoi(argv[2]);
  for(W=a;W<=b;W++)for(H=a;H<=b;H++){
    if((W*H)%7)continue;
    memset(board,0,sizeof(board));nodes=0;
    int r=rec();
    printf("torus %dx%d : %s nodes=%lld\n",W,H,r==1?"TILEABLE":(r==-1?"unknown":"no"),nodes);
    fflush(stdout);
  }
}
