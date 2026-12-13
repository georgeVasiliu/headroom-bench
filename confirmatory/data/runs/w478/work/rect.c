#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
static int W,H,NN;
#define MAXP 60000
int pcells[MAXP][7]; int pn=0;
int pstart[4000]; int plist[MAXP];
int board[4000];
int path[600]; int pathlen; int bestlen=0;
long long nodes=0,nodelim=0;
unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd64(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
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
  nsh=nc;int tmpmin[MAXP];pn=0;
  for(int s=0;s<nsh;s++){int w=0,h=0;
    for(int i=0;i<7;i++){if(cand[s][i][0]+1>w)w=cand[s][i][0]+1;if(cand[s][i][1]+1>h)h=cand[s][i][1]+1;}
    for(int ox=0;ox+w<=W;ox++)for(int oy=0;oy+h<=H;oy++){int mn=NN;
      for(int i=0;i<7;i++){int x=ox+cand[s][i][0],y=oy+cand[s][i][1];int id=y*W+x;pcells[pn][i]=id;if(id<mn)mn=id;}
      tmpmin[pn]=mn;pn++;}}
  for(int i=1;i<pn;i++){int j=i;while(j>0&&tmpmin[j-1]>tmpmin[j]){int t=tmpmin[j];tmpmin[j]=tmpmin[j-1];tmpmin[j-1]=t;int tm[7];memcpy(tm,pcells[j],sizeof tm);memcpy(pcells[j],pcells[j-1],sizeof tm);memcpy(pcells[j-1],tm,sizeof tm);j--;}}
  int idx=0;for(int c=0;c<=NN;c++){pstart[c]=idx;while(idx<pn&&tmpmin[idx]==c){plist[idx]=idx;idx++;}}
}
int dfs(int pos,int pieces){
  if(nodes>nodelim)return -2;
  while(pos<NN&&board[pos])pos++;
  if(pos==NN)return 1;
  nodes++;
  if(pieces>bestlen)bestlen=pieces;
  int s=pstart[pos],e=pstart[pos+1],k=e-s;
  int st=(int)(rnd64()%(unsigned long long)k);
  for(int ii=0;ii<k;ii++){int pi=plist[s+(ii+st)%k];int*c=pcells[pi];int ok=1;
    for(int j=0;j<7;j++)if(board[c[j]]){ok=0;break;}if(!ok)continue;
    for(int j=0;j<7;j++)board[c[j]]=1;
    int r=dfs(pos,pieces+1);
    if(r!=0)return r;
    for(int j=0;j<7;j++)board[c[j]]=0;}
  return 0;
}
int main(int argc,char**argv){
  W=atoi(argv[1]);H=atoi(argv[2]);NN=W*H;
  double tl=atof(argv[3]); long long lim=atoll(argv[4]);
  build();
  clock_t t0=clock(); int found=0;
  for(int r=0;;r++){
    rs=1234567ULL+r*2654435761ULL+1;
    memset(board,0,sizeof(int)*NN);
    nodelim=nodes+lim;
    int res=dfs(0,0);
    if(res==1){found=1;break;}
    if(res==-2){}else{printf("%dx%d: EXHAUSTED nodes=%lld\n",W,H,nodes);break;}
    if((double)(clock()-t0)/CLOCKS_PER_SEC>tl)break;
  }
  printf("%dx%d: %s nodes=%lld best=%d\n",W,H,found?"TILES":"no",nodes,bestlen);
  if(found){ FILE*f=fopen("rectsol.txt","w"); 
    // recompute: rerun deterministic to dump? simpler: store during dfs
    fclose(f);}
  return 0;
}
