#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
static int PX[7]={0,0,0,0,1,2,2}, PY[7]={0,1,2,3,1,0,1};
int W,H,NC;
typedef unsigned __int128 u128;
static int nsh=0; static int shp[8][7][2];
static void addshape(int c[7][2]){int mx=99,my=99;
 for(int i=0;i<7;i++){if(c[i][0]<mx)mx=c[i][0];if(c[i][1]<my)my=c[i][1];}
 int t[7][2];for(int i=0;i<7;i++){t[i][0]=c[i][0]-mx;t[i][1]=c[i][1]-my;}
 for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)if(t[j][0]<t[i][0]||(t[j][0]==t[i][0]&&t[j][1]<t[i][1])){int a=t[i][0],b=t[i][1];t[i][0]=t[j][0];t[i][1]=t[j][1];t[j][0]=a;t[j][1]=b;}
 for(int s=0;s<nsh;s++){int same=1;for(int i=0;i<7;i++)if(shp[s][i][0]!=t[i][0]||shp[s][i][1]!=t[i][1]){same=0;break;}if(same)return;}
 for(int i=0;i<7;i++){shp[nsh][i][0]=t[i][0];shp[nsh][i][1]=t[i][1];}nsh++;}
static void genShapes(void){int b[7][2];for(int i=0;i<7;i++){b[i][0]=PX[i];b[i][1]=PY[i];}
 for(int f=0;f<2;f++)for(int r=0;r<4;r++){int c[7][2];for(int i=0;i<7;i++){int x=b[i][0],y=b[i][1];if(f)x=-x;for(int k=0;k<r;k++){int nx=y,ny=-x;x=nx;y=ny;}c[i][0]=x;c[i][1]=y;}addshape(c);}}
static int np=0; static u128 pm[20000];
static int bycell[400][600]; static int nb[400];
static u128 full;
static int best=0;
static clock_t t0; static double tlim=10; static int timedout=0;
static int sol[400];
static int *bestsol; static int bestsolcap=0;
static void rec(u128 cov,u128 dead,int depth){
  if(depth>best){best=depth; memcpy(bestsol,sol,depth*sizeof(int));
    fprintf(stderr,"best %d (%.1fs)\n",best,(double)(clock()-t0)/CLOCKS_PER_SEC);}
  if(timedout) return;
  if(((double)(clock()-t0)/CLOCKS_PER_SEC)>tlim){timedout=1;return;}
  int freec=0;
  for(int c=0;c<NC;c++) if(!((cov>>c)&1)&&!((dead>>c)&1)) freec++;
  if(depth+freec/7<=best) return;
  int bc=-1,bn=1<<30;
  for(int c=0;c<NC;c++){ if(((cov>>c)&1)||((dead>>c)&1)) continue;
    int cnt2=0; for(int j=0;j<nb[c];j++){ int p=bycell[c][j]; if(!(pm[p]&cov)) {cnt2++; if(cnt2>=bn)break;} }
    if(cnt2<bn){bn=cnt2;bc=c; if(bn==0)break;}
  }
  if(bc<0) return;
  if(bn==0){ rec(cov,dead|((u128)1<<bc),depth); return; }
  for(int j=0;j<nb[bc];j++){int p=bycell[bc][j]; if(pm[p]&cov)continue;
    sol[depth]=p; rec(cov|pm[p],dead,depth+1); if(timedout)return;}
  rec(cov,dead|((u128)1<<bc),depth);
}
int main(int argc,char**argv){
  W=atoi(argv[1]);H=atoi(argv[2]);tlim=argc>3?atof(argv[3]):10;
  t0=clock(); genShapes(); NC=W*H; full=0; for(int i=0;i<NC;i++) full|=(u128)1<<i;
  bestsol=malloc(400*sizeof(int));
  for(int s=0;s<nsh;s++){int mx=0,my=0;for(int i=0;i<7;i++){if(shp[s][i][0]>mx)mx=shp[s][i][0];if(shp[s][i][1]>my)my=shp[s][i][1];}
    for(int tx=0;tx+mx<W;tx++)for(int ty=0;ty+my<H;ty++){u128 m=0;for(int i=0;i<7;i++){int x=tx+shp[s][i][0],y=ty+shp[s][i][1];m|=(u128)1<<(x*H+y);} pm[np++]=m;}}
  for(int i=0;i<NC;i++)nb[i]=0;
  for(int p=0;p<np;p++)for(int c=0;c<NC;c++) if((pm[p]>>c)&1) bycell[c][nb[c]++]=p;
  rec(0,0,0);
  printf("W%d H%d max %d area_bound %d%s\n",W,H,best,NC/7,timedout?" (timeout)":"");
  return 0;
}
