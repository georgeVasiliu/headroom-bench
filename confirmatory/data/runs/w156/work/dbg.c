#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#define N 47
#define CELLS (N*N)
static int base[8][7][2]; static int nshapes;
static int pcell[20000][7];
static int prow[20000][4],prowN[20000]; static unsigned long long pmask[20000][4];
static int nP;
static int *cellPL[CELLS]; static int cellPN[CELLS];
static int norm7cmp(const void*a,const void*b){const int*x=a,*y=b;return x[0]!=y[0]?x[0]-y[0]:x[1]-y[1];}
static void norm7(int c[7][2],int o[7][2]){int mx=99,my=99;for(int i=0;i<7;i++){if(c[i][0]<mx)mx=c[i][0];if(c[i][1]<my)my=c[i][1];}for(int i=0;i<7;i++){o[i][0]=c[i][0]-mx;o[i][1]=c[i][1]-my;}}
static int keycmp(int a[7][2],int b[7][2]){for(int i=0;i<7;i++){if(a[i][0]!=b[i][0])return a[i][0]-b[i][0];if(a[i][1]!=b[i][1])return a[i][1]-b[i][1];}return 0;}
static void genShapes(){int cur[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};int cand[8][7][2];int nc=0;
 for(int r=0;r<4;r++){int t[7][2];for(int i=0;i<7;i++){t[i][0]=cur[i][1];t[i][1]=-cur[i][0];}memcpy(cur,t,sizeof(t));int o[7][2];norm7(cur,o);
  int dup=0;for(int k=0;k<nc;k++)if(keycmp(cand[k],o)==0)dup=1;if(!dup){memcpy(cand[nc],o,sizeof(o));nc++;}
  int m[7][2];for(int i=0;i<7;i++){m[i][0]=-cur[i][0];m[i][1]=cur[i][1];}norm7(m,o);dup=0;for(int k=0;k<nc;k++)if(keycmp(cand[k],o)==0)dup=1;if(!dup){memcpy(cand[nc],o,sizeof(o));nc++;}}
 nshapes=nc;memcpy(base,cand,sizeof(cand));}
int cmpi(const void*a,const void*b){return *(const int*)a-*(const int*)b;}
static int seen[20000][7];static int ns=0;
int main(){
 genShapes();
 for(int s=0;s<nshapes;s++){int w=0,h=0;for(int i=0;i<7;i++){if(base[s][i][0]>w)w=base[s][i][0];if(base[s][i][1]>h)h=base[s][i][1];}
  for(int dx=0;dx+w<N;dx++)for(int dy=0;dy+h<N;dy++){int cells[7];for(int i=0;i<7;i++)cells[i]=(base[s][i][1]+dy)*N+(base[s][i][0]+dx);
   qsort(cells,7,sizeof(int),cmpi);int dup=0;for(int k=0;k<ns&&!dup;k++){int eq=1;for(int i=0;i<7;i++)if(seen[k][i]!=cells[i]){eq=0;break;}if(eq)dup=1;}
   if(dup)continue;memcpy(seen[ns],cells,sizeof(cells));ns++;
   for(int i=0;i<7;i++)pcell[nP][i]=cells[i];
   int rn=0;for(int i=0;i<7;i++){int y=cells[i]/N,x=cells[i]%N;int f=-1;for(int k=0;k<rn;k++)if(prow[nP][k]==y){f=k;break;}if(f<0){f=rn;rn++;prow[nP][f]=y;pmask[nP][f]=0;}pmask[nP][f]|=1ULL<<x;}
   prowN[nP]=rn;nP++;}}
 printf("nP=%d\n",nP);
 for(int c=0;c<CELLS;c++)cellPN[c]=0;
 for(int p=0;p<nP;p++)for(int i=0;i<7;i++)cellPN[pcell[p][i]]++;
 int mx=0;for(int c=0;c<CELLS;c++)if(cellPN[c]>mx)mx=cellPN[c];
 printf("max per cell %d\n",mx);
}
