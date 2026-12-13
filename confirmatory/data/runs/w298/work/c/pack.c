#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define MAXC 4096
#define MAXPL 20000
#define MAXT 4000000
int W,H,NC;
int O[8][7][2]; int oc;
int PL[MAXPL][7]; int np;
int cpStart[MAXC+1]; int cpList[MAXPL*7]; // CSR: for cell, list of placements
char alive[MAXPL]; int cnt[MAXC]; unsigned char board[MAXC];
int trailT[MAXT], trailV[MAXT]; int ttop;
int budgetLeft; long long nodes, nodeLim; int best=0, bestHoles;
int solPL[1000], solN=0;
int cellOfPl[MAXPL];
int order[MAXPL];
unsigned long long rngstate=88172645463325252ULL;
static inline unsigned int xr(){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return (unsigned int)(rngstate>>33);}
void mkp(){
  int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int seen[8][7][2]; int ns=0; int cur[7][2];
  for(int i=0;i<7;i++){cur[i][0]=base[i][0];cur[i][1]=base[i][1];}
  for(int r=0;r<4;r++){
    for(int i=0;i<7;i++){int a=cur[i][0],b=cur[i][1];cur[i][0]=b;cur[i][1]=-a;}
    for(int m=0;m<2;m++){
      int t[7][2];
      for(int i=0;i<7;i++){t[i][0]=m?-cur[i][0]:cur[i][0];t[i][1]=cur[i][1];}
      int mx=99,my=99;
      for(int i=0;i<7;i++){if(t[i][0]<mx)mx=t[i][0];if(t[i][1]<my)my=t[i][1];}
      for(int i=0;i<7;i++){t[i][0]-=mx;t[i][1]-=my;}
      for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)if(t[j][0]<t[i][0]||(t[j][0]==t[i][0]&&t[j][1]<t[i][1])){int a=t[i][0],b=t[i][1];t[i][0]=t[j][0];t[i][1]=t[j][1];t[j][0]=a;t[j][1]=b;}
      int dup=0;
      for(int s=0;s<ns;s++){int same=1;for(int i=0;i<7;i++)if(seen[s][i][0]!=t[i][0]||seen[s][i][1]!=t[i][1]){same=0;break;}if(same){dup=1;break;}}
      if(!dup){for(int i=0;i<7;i++){seen[ns][i][0]=t[i][0];seen[ns][i][1]=t[i][1];}ns++;}
    }
  }
  oc=ns; for(int s=0;s<ns;s++)for(int i=0;i<7;i++){O[s][i][0]=seen[s][i][0];O[s][i][1]=seen[s][i][1];}
}
void build(){
  np=0;
  for(int o=0;o<oc;o++){
    int w=0,h=0;
    for(int i=0;i<7;i++){if(O[o][i][0]>w)w=O[o][i][0];if(O[o][i][1]>h)h=O[o][i][1];}
    for(int ox=0;ox+w<W;ox++)for(int oy=0;oy+h<H;oy++){
      for(int i=0;i<7;i++)PL[np][i]=(oy+O[o][i][1])*W+(ox+O[o][i][0]);
      np++;
    }
  }
  // CSR
  memset(cpStart,0,sizeof(int)*(NC+1));
  for(int p=0;p<np;p++)for(int i=0;i<7;i++)cpStart[PL[p][i]+1]++;
  for(int c=0;c<NC;c++)cpStart[c+1]+=cpStart[c];
  int *fill=malloc(sizeof(int)*(NC+1)); memcpy(fill,cpStart,sizeof(int)*(NC+1));
  for(int p=0;p<np;p++)for(int i=0;i<7;i++)cpList[fill[PL[p][i]]++]=p;
  free(fill);
}
void killPl(int q){
  alive[q]=0; trailT[ttop]=0; trailV[ttop]=q; ttop++;
  for(int i=0;i<7;i++){int d=PL[q][i]; if(board[d]==0){ cnt[d]--; }}
}
int propagate(){ // process forced holes; return 0 fail
  // use a simple scan-based approach: repeatedly scan for cells with cnt==0 that are empty
  static int qq[MAXC]; int qn=0;
  // gather cells with cnt==0 && empty
  for(int c=0;c<NC;c++) if(board[c]==0 && cnt[c]==0) qq[qn++]=c;
  while(qn>0){
    int c=qq[--qn];
    if(board[c]!=0||cnt[c]!=0) continue;
    if(budgetLeft<=0) return 0;
    budgetLeft--; board[c]=2; trailT[ttop]=2; trailV[ttop]=c; ttop++;
    for(int k=cpStart[c];k<cpStart[c+1];k++){int q=cpList[k]; if(alive[q]){ 
        // killing q may reduce cnt of empty cells
        int before=ttop;
        killPl(q);
        for(int i=0;i<7;i++){int d=PL[q][i]; if(board[d]==0&&cnt[d]==0) qq[qn++]=d;}
      }}
  }
  return 1;
}
void placePl(int p){
  for(int i=0;i<7;i++){int c=PL[p][i]; board[c]=1; trailT[ttop]=1; trailV[ttop]=c; ttop++;}
  for(int i=0;i<7;i++){int c=PL[p][i];
    for(int k=cpStart[c];k<cpStart[c+1];k++){int q=cpList[k]; if(alive[q]) killPl(q);}
  }
}
void undoTo(int mark){
  while(ttop>mark){
    ttop--; int t=trailT[ttop], v=trailV[ttop];
    if(t==0){ alive[v]=1; for(int i=0;i<7;i++){int d=PL[v][i]; if(board[d]==0) cnt[d]++;} }
    else if(t==1){ board[v]=0; }
    else { board[v]=0; budgetLeft++; }
  }
}
int dfs(int placed){
  nodes++;
  if(nodes>nodeLim) return 0;
  if(!propagate()) return 0;
  int bestc=-1,bc=1<<30;
  for(int c=0;c<NC;c++) if(board[c]==0){ if(cnt[c]<bc){bc=cnt[c];bestc=c;} }
  if(bestc<0){ if(placed>best){best=placed; bestHoles=0; } return 1; }
  if(bc==0) return 0; // shouldn't happen
  int mark=ttop;
  // placements covering bestc
  int start=cpStart[bestc], end=cpStart[bestc+1];
  int idxs[2000]; int ni=0;
  for(int k=start;k<end;k++){int q=cpList[k]; if(alive[q]) idxs[ni++]=q;}
  // shuffle
  for(int i=ni-1;i>0;i--){int j=xr()%(i+1); int t=idxs[i];idxs[i]=idxs[j];idxs[j]=t;}
  for(int i=0;i<ni;i++){
    int q=idxs[i];
    if(!alive[q]) continue;
    placePl(q);
    if(dfs(placed+1)) return 1;
    undoTo(mark);
    if(nodes>nodeLim) return 0;
  }
  if(budgetLeft>0){
    budgetLeft--; board[bestc]=2; trailT[ttop]=2; trailV[ttop]=bestc; ttop++;
    if(dfs(placed)) return 1;
    undoTo(mark);
  }
  return 0;
}
void reset_state(){
  ttop=0; memset(alive,1,np); for(int c=0;c<NC;c++)cnt[c]=cpStart[c+1]-cpStart[c];
  memset(board,0,NC);
}
int main(int argc,char**argv){
  mkp();
  W=atoi(argv[1]);H=atoi(argv[2]);NC=W*H;
  int b1=atoi(argv[3]),b2=atoi(argv[4]);
  double tlim=atof(argv[5]);
  build();
  clock_t t0=clock();
  for(int bud=b1;bud<=b2;bud++){
    for(int trial=0;trial<200;trial++){
      reset_state(); budgetLeft=bud; nodes=0; nodeLim=2000000; best=0;
      int r=dfs(0);
      double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
      printf("budget %d trial %d -> %s pieces %d (target %d) nodes %lld time %.1f\n",bud,trial,r?"OK":"no",r? (NC-bud)/7 : best, (NC-bud)/7, nodes, el);
      fflush(stdout);
      if(r) break;
      if(el>tlim){ printf("time up\n"); return 0;}
    }
  }
  return 0;
}
