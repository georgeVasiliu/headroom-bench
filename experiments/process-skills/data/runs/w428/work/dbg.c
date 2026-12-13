#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
static int PX[7]={0,0,0,0,1,2,2}, PY[7]={0,1,2,3,1,0,1};
typedef unsigned __int128 u128;
int nsh=0; static int shp[8][7][2];
static void addshape(int c[7][2]){int mx=99,my=99;
 for(int i=0;i<7;i++){if(c[i][0]<mx)mx=c[i][0];if(c[i][1]<my)my=c[i][1];}
 int t[7][2];for(int i=0;i<7;i++){t[i][0]=c[i][0]-mx;t[i][1]=c[i][1]-my;}
 for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)if(t[j][0]<t[i][0]||(t[j][0]==t[i][0]&&t[j][1]<t[i][1])){int a=t[i][0],b=t[i][1];t[i][0]=t[j][0];t[i][1]=t[j][1];t[j][0]=a;t[j][1]=b;}
 for(int s=0;s<nsh;s++){int same=1;for(int i=0;i<7;i++)if(shp[s][i][0]!=t[i][0]||shp[s][i][1]!=t[i][1]){same=0;break;}if(same)return;}
 for(int i=0;i<7;i++){shp[nsh][i][0]=t[i][0];shp[nsh][i][1]=t[i][1];}nsh++;}
int main(){
 int b[7][2];for(int i=0;i<7;i++){b[i][0]=PX[i];b[i][1]=PY[i];}
 for(int f=0;f<2;f++)for(int r=0;r<4;r++){int c[7][2];for(int i=0;i<7;i++){int x=b[i][0],y=b[i][1];if(f)x=-x;for(int k=0;k<r;k++){int nx=y,ny=-x;x=nx;y=ny;}c[i][0]=x;c[i][1]=y;}addshape(c);}
 printf("nsh=%d\n",nsh);
 for(int s=0;s<nsh;s++){printf("shape %d:",s);for(int i=0;i<7;i++)printf(" (%d,%d)",shp[s][i][0],shp[s][i][1]);printf("\n");}
}
