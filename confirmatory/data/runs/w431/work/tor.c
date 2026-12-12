#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static const int PX[7]={0,0,0,0,1,2,2}, PY[7]={0,1,2,3,1,0,1};
int sh[8][7][2]; int nsh=0;
int W,H,NC; int np; int pl[100000][7];
int *cP[1000]; int cCnt[1000];
char occ[1000]; int best; int nodeLim; long nodes;
void normshape(int s[7][2],int out[7][2]){int mx=100,my=100;for(int i=0;i<7;i++){if(s[i][0]<mx)mx=s[i][0];if(s[i][1]<my)my=s[i][1];}for(int i=0;i<7;i++){out[i][0]=s[i][0]-mx;out[i][1]=s[i][1]-my;}}
int isdup(int o[7][2]){int a[7],b[7],i,j;for(i=0;i<7;i++)a[i]=o[i][0]*10+o[i][1];
 for(int s=0;s<nsh;s++){for(i=0;i<7;i++)b[i]=sh[s][i][0]*10+sh[s][i][1];
  int ua[7],ub[7];memcpy(ua,a,sizeof a);memcpy(ub,b,sizeof b);
  for(i=0;i<7;i++)for(j=i+1;j<7;j++){if(ua[j]<ua[i]){int t=ua[i];ua[i]=ua[j];ua[j]=t;}if(ub[j]<ub[i]){int t=ub[i];ub[i]=ub[j];ub[j]=t;}}
  int e=1;for(i=0;i<7;i++)if(ua[i]!=ub[i])e=0; if(e)return 1;}
 return 0;}
void genshapes(){int cur[7][2],o[7][2],i;
 for(i=0;i<7;i++){cur[i][0]=PX[i];cur[i][1]=PY[i];}
 for(int r=0;r<4;r++){int t[7][2];for(i=0;i<7;i++){t[i][0]=cur[i][1];t[i][1]=-cur[i][0];}memcpy(cur,t,sizeof t);
  normshape(cur,o);if(!isdup(o)){memcpy(sh[nsh],o,sizeof o);nsh++;}
  int m[7][2];for(i=0;i<7;i++){m[i][0]=-cur[i][0];m[i][1]=cur[i][1];}normshape(m,o);if(!isdup(o)){memcpy(sh[nsh],o,sizeof o);nsh++;}}}
int ord[100000];
int dfs(int cov){
  if(++nodes>nodeLim) return 0;
  if(cov==NC) return 1;
  int bc=-1,bv=1<<30;
  for(int c=0;c<NC;c++) if(!occ[c]){int k=0;for(int i=0;i<cCnt[c];i++){int q=cP[c][i];int ok=1;for(int j=0;j<7;j++)if(occ[pl[q][j]]){ok=0;break;} if(ok)k++;}
    if(k<bv){bv=k;bc=c;if(k==0)break;}}
  if(bv==0) return 0;
  int cand[600],nc=0;
  for(int i=0;i<cCnt[bc];i++){int q=cP[bc][i];int ok=1;for(int j=0;j<7;j++)if(occ[pl[q][j]]){ok=0;break;} if(ok)cand[nc++]=q;}
  for(int k=0;k<nc;k++){int q=cand[k];for(int j=0;j<7;j++)occ[pl[q][j]]=1;
    if(dfs(cov+7)){printf("piece %d\n",q);for(int j=0;j<7;j++)occ[pl[q][j]]=0;return 1;}
    for(int j=0;j<7;j++)occ[pl[q][j]]=0; if(nodes>nodeLim)return 0;}
  return 0;
}
int main(int argc,char**argv){
  genshapes();
  W=atoi(argv[1]);H=atoi(argv[2]);NC=W*H;nodeLim=atoi(argv[3]);
  for(int i=0;i<NC;i++){cCnt[i]=0;cP[i]=malloc(sizeof(int)*600);}
  np=0;
  for(int s=0;s<nsh;s++)for(int ty=0;ty<H;ty++)for(int tx=0;tx<W;tx++){
    for(int i=0;i<7;i++)pl[np][i]=((ty+sh[s][i][1])%H+H)%H*W+((tx+sh[s][i][0])%W+W)%W;
    for(int i=0;i<7;i++)cP[pl[np][i]][cCnt[pl[np][i]]++]=np;
    np++;}
  memset(occ,0,NC);nodes=0;
  int r=dfs(0);
  printf("torus %dx%d -> %s nodes=%ld\n",W,H,r?"TILABLE":"no",nodes);
  return 0;
}
