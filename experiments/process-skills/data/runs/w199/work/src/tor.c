#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
static int W,H,NC,torus=1;
static int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static int shapes[8][7][2]; static int nsh=0;
static void norm7(int c[7][2]){int mx=1000,my=1000;for(int i=0;i<7;i++){if(c[i][0]<mx)mx=c[i][0];if(c[i][1]<my)my=c[i][1];}
 for(int i=0;i<7;i++){c[i][0]-=mx;c[i][1]-=my;}
 for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)if(c[j][0]<c[i][0]||(c[j][0]==c[i][0]&&c[j][1]<c[i][1])){int a=c[i][0],b=c[i][1];c[i][0]=c[j][0];c[i][1]=c[j][1];c[j][0]=a;c[j][1]=b;}}
static int same7(int a[7][2],int b[7][2]){for(int i=0;i<7;i++)if(a[i][0]!=b[i][0]||a[i][1]!=b[i][1])return 0;return 1;}
static void addshape(int c[7][2]){int t[7][2];memcpy(t,c,sizeof t);norm7(t);for(int i=0;i<nsh;i++)if(same7(shapes[i],t))return;memcpy(shapes[nsh++],t,sizeof t);}
static unsigned long long rs=12345;
static inline unsigned long long xr(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rnd(int m){return m<=0?0:(int)(xr()%(unsigned)m);}
static int rows[60000][7]; static int nr=0;
static int occ[4096]; static long long nodes=0; static long long maxnodes=3000000;
static int bycell[4096][128]; static int nb[4096];
static int sol[2000],nsol=0; static int bestsol[2000],bestn=0;
static int dfs(){
  nodes++;
  if(nodes>maxnodes) return -1;
  int best=-1,bc=999999;
  for(int c=0;c<NC;c++){ if(occ[c])continue; int k=0;
    for(int i=0;i<nb[c];i++){int r=bycell[c][i];int ok=1;for(int j=0;j<7;j++)if(occ[rows[r][j]]){ok=0;break;} if(ok)k++;}
    if(k<bc){bc=k;best=c;if(k==0)break;}
  }
  if(best<0){ if(nsol>bestn){bestn=nsol;memcpy(bestsol,sol,sizeof(int)*nsol);} return 1;}
  if(bc==0) return 0;
  // random order
  int idx[128],ni=0;
  for(int i=0;i<nb[best];i++){int r=bycell[best][i];int ok=1;for(int j=0;j<7;j++)if(occ[rows[r][j]]){ok=0;break;} if(ok)idx[ni++]=r;}
  for(int i=ni-1;i>0;i--){int j=rnd(i+1);int t=idx[i];idx[i]=idx[j];idx[j]=t;}
  for(int i=0;i<ni;i++){
    int r=idx[i];
    for(int j=0;j<7;j++)occ[rows[r][j]]=1;
    sol[nsol++]=r;
    int v=dfs();
    if(v==-1)return -1;
    if(v==1)return 1;
    nsol--;
    for(int j=0;j<7;j++)occ[rows[r][j]]=0;
  }
  return 0;
}
int main(int argc,char**argv){
  W=atoi(argv[1]);H=atoi(argv[2]);if(argc>3)maxnodes=atoll(argv[3]); if(argc>4)rs=atoll(argv[4]);
  NC=W*H;
  int cur[7][2];memcpy(cur,base,sizeof cur);
  for(int r=0;r<4;r++){int nxt[7][2];for(int i=0;i<7;i++){nxt[i][0]=cur[i][1];nxt[i][1]=-cur[i][0];}memcpy(cur,nxt,sizeof cur);addshape(cur);
   int mir[7][2];for(int i=0;i<7;i++){mir[i][0]=-cur[i][0];mir[i][1]=cur[i][1];}addshape(mir);}
  memset(nb,0,sizeof nb);
  for(int s=0;s<nsh;s++){int w=0,h=0;for(int i=0;i<7;i++){if(shapes[s][i][0]+1>w)w=shapes[s][i][0]+1;if(shapes[s][i][1]+1>h)h=shapes[s][i][1]+1;}
   for(int ox=0;ox<W;ox++)for(int oy=0;oy<H;oy++){
     if(!torus && (ox+w>W||oy+h>H))continue;
     int cells[7]; int ok=1;
     for(int i=0;i<7;i++){int x=(ox+shapes[s][i][0])%W,y=(oy+shapes[s][i][1])%H;cells[i]=y*W+x;}
     for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)if(cells[i]==cells[j])ok=0;
     if(!ok)continue;
     for(int i=0;i<7;i++)rows[nr][i]=cells[i];
     for(int i=0;i<7;i++){int c=cells[i];if(nb[c]<128)bycell[c][nb[c]]=nr;nb[c]++;}
     nr++;
   }}
  memset(occ,0,sizeof occ);
  clock_t t0=clock();
  int v=dfs();
  printf("%dx%d torus ncells=%d need=%d res=%s nodes=%lld best=%d time=%.1f\n",W,H,NC,NC/7,v==1?"TILED":(v==-1?"LIMIT":"NO"),nodes,bestn,(double)(clock()-t0)/CLOCKS_PER_SEC);
  return 0;
}
