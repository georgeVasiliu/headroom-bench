#include <stdio.h>
#include <string.h>
#define N 23
int in[N][N]; int pts[600][2]; int np;
int valid(){
  for(int i=0;i<np;i++){int rx=pts[i][0],ry=pts[i][1];
    for(int dx=-N;dx<=N;dx++)for(int dy=-N;dy<=N;dy++){
      if(dx==0&&dy==0) continue;
      int ax=rx+2*dx, ay=ry+2*dy, bx=rx-dx, by=ry-dy;
      if(ax<0||ax>=N||ay<0||ay>=N) continue;
      if(bx<0||bx>=N||by<0||by>=N) continue;
      if(in[ax][ay]&&in[bx][by]) {printf("witness R=(%d,%d) P=(%d,%d) Q=(%d,%d)\n",rx,ry,ax,ay,bx,by); return 0;}
    }
  }
  return 1;
}
int main(){
  memset(in,0,sizeof in); np=0;
  for(int x=0;x<3;x++)for(int y=0;y<3;y++){in[x][y]=1;pts[np][0]=x;pts[np][1]=y;np++;}
  printf("3x3 block valid=%d\n",valid());
  return 0;
}
