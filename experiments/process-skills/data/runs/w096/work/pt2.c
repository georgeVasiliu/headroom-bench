#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int W=7,H=14;
typedef struct{int x[7],y[7];}Sh;
Sh S[8]; int ns;
char occ[64][64];
int found;
typedef struct{int s,ox,oy;}Pl; Pl P[64]; int np_;
void rec(int np){
 if(found) return;
 int x=-1,y=-1;
 for(int yy=0;yy<H&&x<0;yy++)for(int xx=0;xx<W;xx++)if(!occ[yy][xx]){x=xx;y=yy;break;}
 if(x<0){
   found=1;
   for(int i=0;i<np;i++)printf("%d %d %d\n",P[i].s,P[i].ox,P[i].oy);
   return;
 }
 for(int s=0;s<ns&&!found;s++)for(int k=0;k<7&&!found;k++){
   int ox=x-S[s].x[k], oy=y-S[s].y[k];
   int ok=1;int ux[7],uy[7];
   for(int i=0;i<7;i++){int a=((ox+S[s].x[i])%W+W)%W,b=((oy+S[s].y[i])%H+H)%H;if(occ[b][a]){ok=0;break;}ux[i]=a;uy[i]=b;}
   if(!ok)continue;
   for(int i=0;i<7;i++){occ[uy[i]][ux[i]]=1;}
   P[np].s=s;P[np].ox=ox;P[np].oy=oy;
   rec(np+1);
   for(int i=0;i<7;i++){occ[uy[i]][ux[i]]=0;}
 }
}
int main(){
 int Pp[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
 ns=0;
 int cur[7][2]; for(int i=0;i<7;i++){cur[i][0]=Pp[i][0];cur[i][1]=Pp[i][1];}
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
 memset(occ,0,sizeof(occ));found=0;rec(0);
 for(int s=0;s<ns;s++){fprintf(stderr,"shape %d:",s);for(int i=0;i<7;i++)fprintf(stderr," (%d,%d)",S[s].x[i],S[s].y[i]);fprintf(stderr,"\n");}
 return 0;
}
