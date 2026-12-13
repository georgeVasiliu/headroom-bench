#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
static int W,H,NC;
static int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static int shapes[8][7][2]; static int nsh=0;
static void norm7(int c[7][2]){int mx=1000,my=1000;for(int i=0;i<7;i++){if(c[i][0]<mx)mx=c[i][0];if(c[i][1]<my)my=c[i][1];}
 for(int i=0;i<7;i++){c[i][0]-=mx;c[i][1]-=my;}
 for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)if(c[j][0]<c[i][0]||(c[j][0]==c[i][0]&&c[j][1]<c[i][1])){int a=c[i][0],b=c[i][1];c[i][0]=c[j][0];c[i][1]=c[j][1];c[j][0]=a;c[j][1]=b;}}
static int same7(int a[7][2],int b[7][2]){for(int i=0;i<7;i++)if(a[i][0]!=b[i][0]||a[i][1]!=b[i][1])return 0;return 1;}
static void addshape(int c[7][2]){int t[7][2];memcpy(t,c,sizeof t);norm7(t);for(int i=0;i<nsh;i++)if(same7(shapes[i],t))return;memcpy(shapes[nsh++],t,sizeof t);}
static int nr=0; static int rows[40000][7];
static int occ[4096]; static int nodes=0; static long long maxnodes=2000000;
static int sol[1000],nsol=0;
static int bycell[4096][64]; static int nb[4096];
static int dfs(){
  nodes++;
  if(nodes>maxnodes) return -1;
  int best=-1,bc=99999;
  for(int c=0;c<NC;c++){ if(occ[c])continue; int k=0;
    for(int i=0;i<nb[c];i++){int r=bycell[c][i];int ok=1;for(int j=0;j<7;j++)if(occ[rows[r][j]]){ok=0;break;} if(ok)k++;}
    if(k<bc){bc=k;best=c;if(k==0)break;}
  }
  if(best<0) return 1;
  if(bc==0) return 0;
  for(int i=0;i<nb[best];i++){
    int r=bycell[best][i];int ok=1;for(int j=0;j<7;j++)if(occ[rows[r][j]]){ok=0;break;}
    if(!ok)continue;
    for(int j=0;j<7;j++)occ[rows[r][j]]=1;
    sol[nsol++]=r;
    int v=dfs();
    if(v==1)return 1;
    if(v==-1)return -1;
    nsol--;
    for(int j=0;j<7;j++)occ[rows[r][j]]=0;
  }
  return 0;
}
int main(int argc,char**argv){
  W=atoi(argv[1]);H=atoi(argv[2]); if(argc>3)maxnodes=atoll(argv[3]);
  NC=W*H;
  int cur[7][2];memcpy(cur,base,sizeof cur);
  for(int r=0;r<4;r++){int nxt[7][2];for(int i=0;i<7;i++){nxt[i][0]=cur[i][1];nxt[i][1]=-cur[i][0];}memcpy(cur,nxt,sizeof cur);addshape(cur);
   int mir[7][2];for(int i=0;i<7;i++){mir[i][0]=-cur[i][0];mir[i][1]=cur[i][1];}addshape(mir);}
  memset(nb,0,sizeof nb);
  for(int s=0;s<nsh;s++){int w=0,h=0;for(int i=0;i<7;i++){if(shapes[s][i][0]+1>w)w=shapes[s][i][0]+1;if(shapes[s][i][1]+1>h)h=shapes[s][i][1]+1;}
   for(int ox=0;ox+w<=W;ox++)for(int oy=0;oy+h<=H;oy++){
     for(int i=0;i<7;i++)rows[nr][i]=(oy+shapes[s][i][1])*W+ox+shapes[s][i][0];
     for(int i=0;i<7;i++){int c=rows[nr][i];if(nb[c]<64)bycell[c][nb[c]]=nr;nb[c]++;}
     nr++;}}
  memset(occ,0,sizeof occ);
  clock_t t0=clock();
  int v=dfs();
  printf("%dx%d ncells=%d pieces_needed=%d result=%s nodes=%d time=%.1f\n",W,H,NC,NC/7,v==1?"TILES":(v==-1?"NODELIMIT":"NO"),nodes,(double)(clock()-t0)/CLOCKS_PER_SEC);
  if(v==1){printf("solution pieces=%d\n",nsol);}
  return 0;
}
