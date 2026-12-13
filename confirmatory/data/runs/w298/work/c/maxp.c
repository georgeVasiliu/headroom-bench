#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int W,H,BUD;
signed char board[4096];
int O[8][7][2]; int oc;
long long nodes=0, nodeLim=2000000000LL;
int stop=0;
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
int rec(int holesLeft,int placed){
  nodes++;
  if(nodes>nodeLim){stop=1;return 0;}
  int i=0; while(i<W*H&&board[i])i++;
  if(i>=W*H) return 1;
  int fx=i%W, fy=i/W;
  for(int o=0;o<oc;o++)for(int k=0;k<7;k++){
    int ox=fx-O[o][k][0], oy=fy-O[o][k][1];
    int ok=1; int cs[7];
    for(int j=0;j<7;j++){
      int x=ox+O[o][j][0], y=oy+O[o][j][1];
      if(x<0||y<0||x>=W||y>=H||board[y*W+x]){ok=0;break;}
      cs[j]=y*W+x;
    }
    if(!ok)continue;
    for(int j=0;j<7;j++)board[cs[j]]=1;
    if(rec(holesLeft,placed+1))return 1;
    for(int j=0;j<7;j++)board[cs[j]]=0;
    if(stop)return 0;
  }
  if(holesLeft>0){
    board[i]=2;
    if(rec(holesLeft-1,placed))return 1;
    board[i]=0;
  }
  return 0;
}
int main(int argc,char**argv){
  mkp();
  int w1=atoi(argv[1]),w2=atoi(argv[2]),h1=atoi(argv[3]),h2=atoi(argv[4]);
  for(W=w1;W<=w2;W++)for(H=h1;H<=h2;H++){
    int A=W*H; int best=-1;
    for(int t=A/7;t>=0;t--){
      int bud=A-7*t;
      if(bud>12) continue;
      memset(board,0,sizeof(board));nodes=0;stop=0;
      if(rec(bud,0)){best=t;break;}
      if(stop)break;
    }
    printf("%dx%d area=%d max=%d nodes=%lld%s\n",W,H,A,best,nodes,stop?" TIMEOUT":"");
    fflush(stdout);
  }
}
