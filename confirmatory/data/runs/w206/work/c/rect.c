#include <stdio.h>
#include <string.h>
#include <stdlib.h>
int W,H;
int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
int ori[8][7][2]; int nori=0;
int grid[20][20]; int sol[20][20][3]; // store ori idx, x,y
int found=0, maxfound=1;
int cmp(const void*a,const void*b){int*x=(int*)a,*y=(int*)b;return (x[0]-y[0])*100+(x[1]-y[1]);}
void mkori(){
  int cur[7][2],tmp[7][2];
  for(int i=0;i<7;i++){cur[i][0]=base[i][0];cur[i][1]=base[i][1];}
  for(int r=0;r<4;r++){
    for(int m=0;m<2;m++){
      for(int i=0;i<7;i++){tmp[i][0]= m? -cur[i][0]:cur[i][0]; tmp[i][1]=cur[i][1];}
      int mx=99,my=99;for(int i=0;i<7;i++){if(tmp[i][0]<mx)mx=tmp[i][0];if(tmp[i][1]<my)my=tmp[i][1];}
      int c[7][2];for(int i=0;i<7;i++){c[i][0]=tmp[i][0]-mx;c[i][1]=tmp[i][1]-my;}
      qsort(c,7,sizeof(c[0]),cmp);
      int dup=0;for(int j=0;j<nori;j++){int same=1;for(int i=0;i<7;i++)if(ori[j][i][0]!=c[i][0]||ori[j][i][1]!=c[i][1]){same=0;break;}if(same){dup=1;break;}}
      if(!dup){for(int i=0;i<7;i++){ori[nori][i][0]=c[i][0];ori[nori][i][1]=c[i][1];}nori++;}
    }
    // rotate
    int n2[7][2]; for(int i=0;i<7;i++){n2[i][0]=cur[i][1];n2[i][1]=-cur[i][0];}
    int mx=99,my=99;for(int i=0;i<7;i++){if(n2[i][0]<mx)mx=n2[i][0];if(n2[i][1]<my)my=n2[i][1];}
    for(int i=0;i<7;i++){cur[i][0]=n2[i][0]-mx;cur[i][1]=n2[i][1]-my;}
  }
}
int solve(int placed){
  int bx=-1,by=-1;
  for(int y=0;y<H&&bx<0;y++)for(int x=0;x<W;x++)if(!grid[y][x]){bx=x;by=y;break;}
  if(bx<0){found=placed;return 1;}
  for(int o=0;o<nori;o++){
    // align some cell of ori to (bx,by): for each cell of ori
    for(int k=0;k<7;k++){
      int ox=bx-ori[o][k][0], oy=by-ori[o][k][1];
      int ok=1;
      for(int i=0;i<7;i++){int x=ox+ori[o][i][0],y=oy+ori[o][i][1];
        if(x<0||x>=W||y<0||y>=H||grid[y][x]){ok=0;break;}}
      if(!ok)continue;
      for(int i=0;i<7;i++){int x=ox+ori[o][i][0],y=oy+ori[o][i][1];grid[y][x]=placed+1;}
      if(solve(placed+1))return 1;
      for(int i=0;i<7;i++){int x=ox+ori[o][i][0],y=oy+ori[o][i][1];grid[y][x]=0;}
    }
  }
  return 0;
}
int main(int argc,char**argv){
  mkori();
  printf("nori=%d\n",nori);
  int maxd=atoi(argv[1]);
  for(H=1;H<=maxd;H++)for(W=H;W<=maxd;W++){
    if((W*H)%7)continue;
    memset(grid,0,sizeof(grid));
    if(solve(0))printf("%dx%d tiles\n",W,H);
  }
  return 0;
}
