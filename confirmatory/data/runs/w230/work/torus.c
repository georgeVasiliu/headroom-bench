#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static const int PX[7]={0,0,0,0,1,2,2};
static const int PY[7]={0,1,2,3,1,0,1};
#define MAXR 200000
int ori[8][7][2]; int nOr=0;
int L[MAXR],R[MAXR],U[MAXR],D[MAXR],COL[MAXR],ROWID[MAXR];
int *S; int nn,root=0;
int nRows=0; int rowCells[40000][7];
int sol[5000]; int nsol=0;
long long nodes=0,nodeLimit=1e9; int aborted=0;
static unsigned long long rngs=88172645463325252ULL;
static inline unsigned long long rnd(){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return rngs; }

void addRow(int*cells,int rid){
  int first=-1;
  for(int i=0;i<7;i++){
    int c=cells[i]; int node=nn++;
    COL[node]=c;ROWID[node]=rid; int h=c+1;
    U[node]=U[h];D[node]=h;D[U[h]]=node;U[h]=node;S[c]++;
    if(i==0){L[node]=node;R[node]=node;first=node;}
    else{L[node]=L[first];R[node]=first;R[L[first]]=node;L[first]=node;}
  }
}
void cover(int c){ int h=c+1; R[L[h]]=R[h];L[R[h]]=L[h];
  for(int i=D[h];i!=h;i=D[i]) for(int j=R[i];j!=i;j=R[j]){U[D[j]]=U[j];D[U[j]]=D[j];S[COL[j]]--;} }
void uncover(int c){ int h=c+1;
  for(int i=U[h];i!=h;i=U[i]) for(int j=L[i];j!=i;j=L[j]){S[COL[j]]++;U[D[j]]=j;D[U[j]]=j;}
  R[L[h]]=h;L[R[h]]=h; }
int search(int budget){
  if(aborted)return 0;
  if(++nodes>nodeLimit){aborted=1;return 0;}
  if(R[root]==root)return 1;
  int best=-1,bestS=1<<30;
  for(int h=R[root];h!=root;h=R[h]){int c=h-1;if(S[c]<bestS){bestS=S[c];best=c;if(bestS<=1)break;}}
  if(bestS==0){ if(budget==0)return 0; cover(best); if(search(budget-1))return 1; uncover(best); return 0; }
  int h=best+1;
  for(int i=D[h];i!=h;){ int nxt=D[i];
    for(int j=R[i];j!=i;j=R[j])cover(COL[j]); cover(COL[i]);
    sol[nsol++]=ROWID[i];
    if(search(budget))return 1;
    nsol--;
    for(int j=L[i];j!=i;j=L[j])uncover(COL[j]); uncover(COL[i]);
    i=nxt; }
  if(budget>0){ cover(best); if(search(budget-1))return 1; uncover(best); }
  return 0;
}
int main(int argc,char**argv){
  int W=atoi(argv[1]),H=atoi(argv[2]); int budget=atoi(argv[3]); nodeLimit=atoll(argv[4]);
  int NC=W*H;
  for(int i=0;i<7;i++){}
  /* orientations */
  int cur[7][2]; for(int i=0;i<7;i++){cur[i][0]=PX[i];cur[i][1]=PY[i];}
  for(int t=0;t<4;t++){
    for(int s=0;s<2;s++){
      int tmp[7][2]; for(int i=0;i<7;i++){tmp[i][0]=s?-cur[i][0]:cur[i][0];tmp[i][1]=cur[i][1];}
      int mx=99,my=99; for(int i=0;i<7;i++){if(tmp[i][0]<mx)mx=tmp[i][0];if(tmp[i][1]<my)my=tmp[i][1];}
      for(int i=0;i<7;i++){tmp[i][0]-=mx;tmp[i][1]-=my;}
      int dup=0;
      for(int k=0;k<nOr&&!dup;k++){int same=1;for(int a=0;a<7&&same;a++){int f=0;for(int b=0;b<7;b++)if(ori[k][b][0]==tmp[a][0]&&ori[k][b][1]==tmp[a][1]){f=1;break;}if(!f)same=0;}if(same)dup=1;}
      if(!dup){for(int i=0;i<7;i++){ori[nOr][i][0]=tmp[i][0];ori[nOr][i][1]=tmp[i][1];}nOr++;}
    }
    int rot[7][2]; for(int i=0;i<7;i++){rot[i][0]=cur[i][1];rot[i][1]=-cur[i][0];}
    int mx=99,my=99; for(int i=0;i<7;i++){if(rot[i][0]<mx)mx=rot[i][0];if(rot[i][1]<my)my=rot[i][1];}
    for(int i=0;i<7;i++){rot[i][0]-=mx;rot[i][1]-=my;}
    memcpy(cur,rot,sizeof(rot));
  }
  for(int o=0;o<nOr;o++){
    int w=0,h=0; for(int i=0;i<7;i++){if(ori[o][i][0]>w)w=ori[o][i][0];if(ori[o][i][1]>h)h=ori[o][i][1];}
    for(int ty=0;ty<H;ty++)for(int tx=0;tx<W;tx++){
      if(nRows>=40000){fprintf(stderr,"toomany\n");return 1;}
      for(int i=0;i<7;i++){int x=(tx+ori[o][i][0])%W,y=(ty+ori[o][i][1])%H;rowCells[nRows][i]=y*W+x;}
      nRows++;
    }
  }
  S=calloc(NC+1,sizeof(int));
  nn=NC+1; root=0; L[root]=root;R[root]=root;
  int *co=malloc(sizeof(int)*NC); for(int c=0;c<NC;c++)co[c]=c;
  for(int i=NC-1;i>0;i--){int j=(int)(rnd()%(unsigned)(i+1));int t=co[i];co[i]=co[j];co[j]=t;}
  for(int k=0;k<NC;k++){int c=co[k];int h=c+1;COL[h]=c;U[h]=h;D[h]=h;int last=L[root];R[last]=h;L[h]=last;R[h]=root;L[root]=h;}
  /*roworder*/
  for(int i=0;i<nRows;i++) addRow(rowCells[i],i);
  int ok=search(budget);
  printf("%dx%d budget=%d -> %s pieces=%d nodes=%lld\n",W,H,budget,ok?"TILED":"fail",nsol,nodes);
  return ok?0:1;
}
