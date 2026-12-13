#include <stdio.h>
#include <string.h>
#include <stdlib.h>
int N,M; int g[64][64];
int shapes[8][7][2]; int nsh;
int nodes; long long nodeLimit;
void genshapes(int P[7][2],int n){
  int cur[7][2]; memcpy(cur,P,sizeof(int)*14); nsh=0;
  for(int r=0;r<4;r++){
    for(int f=0;f<2;f++){
      int t[7][2];
      for(int i=0;i<n;i++){t[i][0]=f?-cur[i][0]:cur[i][0];t[i][1]=cur[i][1];}
      int mx=99,my=99;for(int i=0;i<n;i++){if(t[i][0]<mx)mx=t[i][0];if(t[i][1]<my)my=t[i][1];}
      for(int i=0;i<n;i++){t[i][0]-=mx;t[i][1]-=my;}
      for(int i=0;i<n;i++)for(int j=i+1;j<n;j++) if(t[i][0]>t[j][0]||(t[i][0]==t[j][0]&&t[i][1]>t[j][1])){int a=t[i][0],b=t[i][1];t[i][0]=t[j][0];t[i][1]=t[j][1];t[j][0]=a;t[j][1]=b;}
      int dup=0;
      for(int s=0;s<nsh;s++){int same=1;for(int i=0;i<n;i++) if(shapes[s][i][0]!=t[i][0]||shapes[s][i][1]!=t[i][1]){same=0;break;} if(same){dup=1;break;}}
      if(!dup){memcpy(shapes[nsh],t,sizeof(int)*14);nsh++;}
    }
    int t2[7][2];for(int i=0;i<n;i++){t2[i][0]=cur[i][1];t2[i][1]=-cur[i][0];}
    memcpy(cur,t2,sizeof(int)*14);
  }
}
int PS;
int dfs(int x,int y){
  int cx=-1,cy=-1;
  for(int yy=y;yy<M;yy++){for(int xx=(yy==y?x:0);xx<N;xx++) if(!g[xx][yy]){cx=xx;cy=yy;goto got;}}
  got:
  if(cx<0) return 1;
  if(++nodes>nodeLimit) return 0;
  for(int s=0;s<nsh;s++)for(int k=0;k<PS;k++){
    int ox=cx-shapes[s][k][0], oy=cy-shapes[s][k][1];
    int ok=1;
    for(int i=0;i<PS;i++){int px=ox+shapes[s][i][0],py=oy+shapes[s][i][1];
      if(px<0||py<0||px>=N||py>=M||g[px][py]){ok=0;break;}}
    if(!ok) continue;
    for(int i=0;i<PS;i++) g[ox+shapes[s][i][0]][oy+shapes[s][i][1]]=1;
    if(dfs(cx,cy)) return 1;
    for(int i=0;i<PS;i++) g[ox+shapes[s][i][0]][oy+shapes[s][i][1]]=0;
  }
  return 0;
}
int trytile(int a,int b){ N=a;M=b; memset(g,0,sizeof(g)); nodes=0; return dfs(0,0); }
int main(){
  nodeLimit=1000000; int Lt[7][2]={{0,0},{0,1},{1,0}}; PS=3; genshapes(Lt,3);
  printf("sanity L-tromino 2x3=%d (want 1) 3x3=%d (want 0)\n",trytile(2,3),trytile(3,3));
  int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}}; PS=7; genshapes(P,7);
  nodeLimit=3000000;
  for(int a=2;a<=30;a++)for(int b=a;b<=30;b++){
    if((a*b)%7) continue;
    int r=trytile(a,b);
    printf("%dx%d -> %d nodes %d\n",a,b,r,nodes); fflush(stdout);
  }
  return 0;
}
