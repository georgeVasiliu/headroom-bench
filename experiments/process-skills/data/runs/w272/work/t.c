#include <stdio.h>
#include <string.h>
int W,H,occ[64][64],rem,cnt;
int ori[8][7][2],nori;
int dfs(){
  if(rem==0)return 1;
  int bx=-1,by=-1;
  for(int y=0;y<H&&bx<0;y++)for(int x=0;x<W;x++)if(!occ[x][y]){bx=x;by=y;break;}
  for(int k=0;k<nori;k++)for(int a=0;a<7;a++){
    int dx=bx-ori[k][a][0],dy=by-ori[k][a][1],ok=1;
    for(int i=0;i<7;i++){int x=ori[k][i][0]+dx,y=ori[k][i][1]+dy;if(x<0||y<0||x>=W||y>=H||occ[x][y]){ok=0;break;}}
    if(!ok)continue;
    for(int i=0;i<7;i++)occ[ori[k][i][0]+dx][ori[k][i][1]+dy]=1;
    rem-=7;cnt++;
    int r=dfs();if(r==1)return 1;
    cnt--;rem+=7;
    for(int i=0;i<7;i++)occ[ori[k][i][0]+dx][ori[k][i][1]+dy]=0;
  }
  return 0;
}
int main(){nori=1;for(int i=0;i<7;i++){ori[0][i][0]=i;ori[0][i][1]=0;}
 for(int w=1;w<=14;w++)for(int h=1;h<=14;h++){if(w*h%7)continue;W=w;H=h;memset(occ,0,sizeof occ);rem=w*h;cnt=0;printf("%dx%d %d\n",w,h,dfs());}
}
