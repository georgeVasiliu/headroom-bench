#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#define N 47
#define NN (N*N)
#define HBITS 24
#define HSIZE (1u<<HBITS)
static uint32_t *htab;
unsigned char board[NN];
int pcells[20000][7]; int pstart[NN+1]; int plist[20000]; int pn=0;
int path[400]; int pathlen=0; int bestpath[400]; int bestlen=0;
long long nodes=0, memohit=0;
int SHP[8][7][2]; int nsh=0;
void normshape(int c[7][2]){int mx=999,my=999;for(int i=0;i<7;i++){if(c[i][0]<mx)mx=c[i][0];if(c[i][1]<my)my=c[i][1];}for(int i=0;i<7;i++){c[i][0]-=mx;c[i][1]-=my;}
 for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)if(c[j][0]<c[i][0]||(c[j][0]==c[i][0]&&c[j][1]<c[i][1])){int t=c[i][0];c[i][0]=c[j][0];c[j][0]=t;t=c[i][1];c[i][1]=c[j][1];c[j][1]=t;}}
int eqs(int a[7][2],int b[7][2]){for(int i=0;i<7;i++)if(a[i][0]!=b[i][0]||a[i][1]!=b[i][1])return 0;return 1;}
void build(){
  int cur[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int cand[16][7][2];int nc=0;
  for(int r=0;r<4;r++){
    for(int i=0;i<7;i++){int x=cur[i][0],y=cur[i][1];cur[i][0]=y;cur[i][1]=-x;}
    int t[7][2];for(int i=0;i<7;i++){t[i][0]=cur[i][0];t[i][1]=cur[i][1];}normshape(t);
    int dup=0;for(int i=0;i<nc;i++)if(eqs(cand[i],t))dup=1;if(!dup){memcpy(cand[nc],t,sizeof t);nc++;}
    int u[7][2];for(int i=0;i<7;i++){u[i][0]=-cur[i][0];u[i][1]=cur[i][1];}normshape(u);
    dup=0;for(int i=0;i<nc;i++)if(eqs(cand[i],u))dup=1;if(!dup){memcpy(cand[nc],u,sizeof u);nc++;}
  }
  nsh=nc;int tmpmin[20000];pn=0;
  for(int s=0;s<nsh;s++){int w=0,h=0;
    for(int i=0;i<7;i++){if(cand[s][i][0]+1>w)w=cand[s][i][0]+1;if(cand[s][i][1]+1>h)h=cand[s][i][1]+1;}
    for(int ox=0;ox+w<=N;ox++)for(int oy=0;oy+h<=N;oy++){int mn=NN;
      for(int i=0;i<7;i++){int x=ox+cand[s][i][0],y=oy+cand[s][i][1];int id=y*N+x;pcells[pn][i]=id;if(id<mn)mn=id;}
      tmpmin[pn]=mn;pn++;}}
  for(int i=1;i<pn;i++){int j=i;while(j>0&&tmpmin[j-1]>tmpmin[j]){int t=tmpmin[j];tmpmin[j]=tmpmin[j-1];tmpmin[j-1]=t;int tm[7];memcpy(tm,pcells[j],sizeof tm);memcpy(pcells[j],pcells[j-1],sizeof tm);memcpy(pcells[j-1],tm,sizeof tm);j--;}}
  int idx=0;for(int c=0;c<=NN;c++){pstart[c]=idx;while(idx<pn&&tmpmin[idx]==c){plist[idx]=idx;idx++;}}
}
static inline uint32_t hashk(uint32_t k){ k^=k>>16; k*=0x7feb352du; k^=k>>15; k*=0x846ca68bu; k^=k>>16; return k; }
static inline int memo_has(uint32_t key){
  uint32_t h=hashk(key)&(HSIZE-1);
  for(int i=0;i<8;i++){ uint32_t v=htab[h]; if(v==0) return 0; if(v==key+1) return 1; h=(h+1)&(HSIZE-1);}
  return 0;
}
static inline void memo_add(uint32_t key){
  uint32_t h=hashk(key)&(HSIZE-1);
  for(int i=0;i<8;i++){ if(htab[h]==0){htab[h]=key+1;return;} h=(h+1)&(HSIZE-1);}
}
int dfs(int p,int holes){
  while(p<NN&&board[p])p++;
  if(p==NN)return holes==4;
  nodes++;
  if(pathlen>bestlen){bestlen=pathlen;memcpy(bestpath,path,pathlen*sizeof(int));}
  int x=p%N,y=p/N;
  uint32_t mask=0;
  for(int dy=0;dy<4;dy++){int yy=y+dy;if(yy>=N)break;for(int dx=0;dx<4;dx++){int xx=x+dx;if(xx>=N)break;if(board[yy*N+xx])mask|=1u<<(dy*4+dx);}}
  uint32_t key=(uint32_t)p|(mask<<12)|((uint32_t)holes<<28);
  if(memo_has(key)){memohit++;return 0;}
  int s=pstart[p],e=pstart[p+1];
  for(int ii=s;ii<e;ii++){int pi=plist[ii];int*c=pcells[pi];int ok=1;
    for(int j=0;j<7;j++)if(board[c[j]]){ok=0;break;}if(!ok)continue;
    for(int j=0;j<7;j++)board[c[j]]=1;
    path[pathlen++]=pi;
    int r=dfs(p,pathlen>=0?holes:holes);
    if(r){return 1;}
    pathlen--;
    for(int j=0;j<7;j++)board[c[j]]=0;}
  if(holes<4){board[p]=1;int r=dfs(p+1,holes+1);if(r)return 1;board[p]=0;}
  memo_add(key);
  return 0;
}
int main(int argc,char**argv){
  double tl=atof(argv[1]);
  htab=calloc(HSIZE,sizeof(uint32_t));
  if(!htab){printf("alloc fail\n");return 1;}
  build();
  fprintf(stderr,"placements %d\n",pn);
  clock_t t0=clock();
  int r=dfs(0,0);
  double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
  fprintf(stderr,"res=%d nodes=%lld memohit=%lld time=%.1f\n",r,nodes,memohit,el);
  FILE*f=fopen("prof.txt","w");
  int len = r? pathlen : bestlen;
  int *src = r? path : bestpath;
  for(int i=0;i<len;i++){for(int j=0;j<7;j++)fprintf(f,"%d %d ",pcells[src[i]][j]%N,pcells[src[i]][j]/N);fprintf(f,"\n");}
  fclose(f);
  printf("pieces=%d\n",len);
  return 0;
}
