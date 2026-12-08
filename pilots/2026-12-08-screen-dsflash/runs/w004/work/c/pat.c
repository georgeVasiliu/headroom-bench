#include <stdio.h>
#include <stdlib.h>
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
      if(in[ax][ay]&&in[bx][by]) return 0;
    }
  }
  return 1;
}
int main(){
  /* family 1: all subsets of mod-3 classes */
  int best=0; int bestmask=0;
  for(int mask=0;mask<512;mask++){
    np=0; memset(in,0,sizeof in);
    for(int x=0;x<N;x++)for(int y=0;y<N;y++){
      int c=(x%3)*3+(y%3);
      if(mask>>c&1){ in[x][y]=1; pts[np][0]=x;pts[np][1]=y;np++; }
    }
    if(np>best && valid()){best=np;bestmask=mask;}
  }
  printf("mod3 classes best=%d mask=%d\n",best,bestmask);
  /* family 2: ax+by=c mod m */
  int best2=0;
  for(int m=2;m<=12;m++)for(int a=0;a<m;a++)for(int b=0;b<m;b++)for(int c=0;c<m;c++){
    np=0; memset(in,0,sizeof in);
    for(int x=0;x<N;x++)for(int y=0;y<N;y++){
      if((a*x+b*y)%m==c%m){ in[x][y]=1; pts[np][0]=x;pts[np][1]=y;np++; }
    }
    if(np>best2 && valid()){best2=np; printf("  affine m=%d a=%d b=%d c=%d size=%d\n",m,a,b,c,np);}
  }
  printf("affine best=%d\n",best2);
  /* family 3: x in A or y in A style: x%m in {values}, y%m similar: handled partly by affine; try x%m<c */
  return 0;
}
