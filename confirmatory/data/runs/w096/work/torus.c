#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int W,H;
typedef struct{int x[7],y[7];}Sh;
Sh S[8]; int ns;
char occ[64][64];
long long count; int want;
int firstempty(int*cx,int*cy){for(int y=0;y<H;y++)for(int x=0;x<W;x++)if(!occ[y][x]){*cx=x;*cy=y;return 1;}return 0;}
void rec(void){
 if(count>=want) return;
 int x,y;
 if(!firstempty(&x,&y)){count++;return;}
 for(int s=0;s<ns;s++)for(int k=0;k<7;k++){
   int ox=x-S[s].x[k], oy=y-S[s].y[k];
   int ok=1;int ux[7],uy[7];
   for(int i=0;i<7;i++){int a=((ox+S[s].x[i])%W+W)%W,b=((oy+S[s].y[i])%H+H)%H;if(occ[b][a]){ok=0;break;}ux[i]=a;uy[i]=b;}
   if(!ok)continue;
   for(int i=0;i<7;i++)occ[uy[i]][ux[i]]=1;
   rec();
   for(int i=0;i<7;i++)occ[uy[i]][ux[i]]=0;
 }
}
int main(int argc,char**argv){
 W=atoi(argv[1]);H=atoi(argv[2]);want=atoi(argv[3]);
 int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
 ns=0;
 int cur[7][2]; for(int i=0;i<7;i++){cur[i][0]=P[i][0];cur[i][1]=P[i][1];}
 for(int r=0;r<4;r++){
   for(int m=0;m<2;m++){
     int t[7][2];
     for(int i=0;i<7;i++){int a=cur[i][0],b=cur[i][1];if(m)a=-a;t[i][0]=a;t[i][1]=b;}
     int mnx=99,mny=99;for(int i=0;i<7;i++){if(t[i][0]<mnx)mnx=t[i][0];if(t[i][1]<mny)mny=t[i][1];}
     int dup=0;
     for(int j=0;j<ns;j++){int eq=1;for(int i=0;i<7;i++){int a=t[i][0]-mnx,b=t[i][1]-mny;int f=0;for(int k=0;k<7;k++)if(S[j].x[k]==a&&S[j].y[k]==b){f=1;break;}if(!f){eq=0;break;}}if(eq){dup=1;break;}}
     if(!dup){for(int i=0;i<7;i++){S[ns].x[i]=t[i][0]-mnx;S[ns].y[i]=t[i][1]-mny;}ns++;}
   }
   int n2[7][2];for(int i=0;i<7;i++){n2[i][0]=cur[i][1];n2[i][1]=-cur[i][0];}
   memcpy(cur,n2,sizeof(n2));
 }
 if(W*H%7){printf("%dx%d: area not divisible\n",W,H);return 0;}
 memset(occ,0,sizeof(occ));
 count=0;rec();
 printf("torus %dx%d: %lld tilings\n",W,H,count);
 return 0;
}
