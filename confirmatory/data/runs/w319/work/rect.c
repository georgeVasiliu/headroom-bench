#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef unsigned long long u64;
#define MAXN 400
int W,H,N;
typedef struct { int c[7]; } Pl;
Pl pl[200000]; int np;
int cellcnt[MAXN]; int cellpl[MAXN][2000];
u64 used; // up to 64 cells only
// use arrays for larger
unsigned char occ[MAXN];
int sol[1000],nsol;
int nodes;
int dfs(){
  nodes++;
  if(nodes>200000000) return -1;
  // find empty cell with fewest available placements
  int best=-1,bc=1e9;
  for(int i=0;i<N;i++) if(!occ[i]){
    int cnt=0;
    for(int k=0;k<cellcnt[i];k++){ Pl*p=&pl[cellpl[i][k]]; int ok=1; for(int j=0;j<7;j++) if(occ[p->c[j]]){ok=0;break;} if(ok)cnt++; }
    if(cnt==0) return 0;
    if(cnt<bc){bc=cnt;best=i;if(cnt==1)break;}
  }
  if(best<0) return 1;
  for(int k=0;k<cellcnt[best];k++){
    Pl*p=&pl[cellpl[best][k]]; int ok=1; for(int j=0;j<7;j++) if(occ[p->c[j]]){ok=0;break;} if(!ok)continue;
    for(int j=0;j<7;j++) occ[p->c[j]]=1; sol[nsol++]=cellpl[best][k];
    int r=dfs(); if(r) return r;
    nsol--; for(int j=0;j<7;j++) occ[p->c[j]]=0;
  }
  return 0;
}
int shapes[8][7][2]; int nsh;
void norm(int c[7][2]){int mx=99,my=99;for(int i=0;i<7;i++){if(c[i][0]<mx)mx=c[i][0];if(c[i][1]<my)my=c[i][1];}for(int i=0;i<7;i++){c[i][0]-=mx;c[i][1]-=my;} // sort
 for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)if(c[j][0]<c[i][0]||(c[j][0]==c[i][0]&&c[j][1]<c[i][1])){int t=c[i][0];c[i][0]=c[j][0];c[j][0]=t;t=c[i][1];c[i][1]=c[j][1];c[j][1]=t;}}
int addshape(int s[7][2]){for(int q=0;q<nsh;q++){int same=1;for(int i=0;i<7;i++)if(shapes[q][i][0]!=s[i][0]||shapes[q][i][1]!=s[i][1]){same=0;break;}if(same)return 0;}for(int i=0;i<7;i++){shapes[nsh][i][0]=s[i][0];shapes[nsh][i][1]=s[i][1];}nsh++;return 1;}
int main(int argc,char**argv){
 W=atoi(argv[1]);H=atoi(argv[2]);N=W*H; if(N%7){printf("area no\n");return 0;}
 int p[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
 int cur[7][2];for(int i=0;i<7;i++){cur[i][0]=p[i][0];cur[i][1]=p[i][1];}
 for(int r=0;r<4;r++){
   for(int i=0;i<7;i++){int x=cur[i][0],y=cur[i][1];cur[i][0]=y;cur[i][1]=-x;}
   int s[7][2];for(int i=0;i<7;i++){s[i][0]=cur[i][0];s[i][1]=cur[i][1];}norm(s);addshape(s);
   for(int i=0;i<7;i++){s[i][0]=-cur[i][0];s[i][1]=cur[i][1];}norm(s);addshape(s);
 }
 np=0;memset(cellcnt,0,sizeof(cellcnt));
 for(int si=0;si<nsh;si++){
   int sw=0,sh=0;for(int i=0;i<7;i++){if(shapes[si][i][0]+1>sw)sw=shapes[si][i][0]+1;if(shapes[si][i][1]+1>sh)sh=shapes[si][i][1]+1;}
   for(int dx=0;dx+sw<=W;dx++)for(int dy=0;dy+sh<=H;dy++){
     for(int i=0;i<7;i++) pl[np].c[i]=(shapes[si][i][0]+dx)*H+(shapes[si][i][1]+dy);
     for(int i=0;i<7;i++){int c=pl[np].c[i]; if(cellcnt[c]<2000) cellpl[c][cellcnt[c]++]=np;}
     np++;
   }
 }
 memset(occ,0,sizeof(occ));nsol=0;nodes=0;
 int r=dfs();
 printf("W=%d H=%d np=%d result=%d nodes=%d\n",W,H,np,r,nodes);
 if(r==1){for(int i=0;i<nsol;i++){for(int j=0;j<7;j++)printf("%d ",pl[sol[i]].c[j]);printf("\n");}}
}
