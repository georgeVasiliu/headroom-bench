#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 47
#define CELLS (N*N)
#define MAXP 20000
static int base[8][7][2];
static int nshapes;
static int pcell[MAXP][7];
static int prow[MAXP][4], prowN[MAXP];
static unsigned long long pmask[MAXP][4];
static int nP;
static int cellPL[CELLS][80], cellPN[CELLS];
static unsigned long long cov[N];
static unsigned char hole[CELLS];
static int stackP[MAXP]; static int stackN;
static int bestDepth; static int bestSol[400]; static int bestN;
static long long nodes;
static double tlimit; static struct timespec t0;
static int stopFlag;
static double elapsed(){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return (t.tv_sec-t0.tv_sec)+1e-9*(t.tv_nsec-t0.tv_nsec);}
static void norm7(int c[7][2],int o[7][2]){
  int mx=1000,my=1000;
  for(int i=0;i<7;i++){if(c[i][0]<mx)mx=c[i][0];if(c[i][1]<my)my=c[i][1];}
  for(int i=0;i<7;i++){o[i][0]=c[i][0]-mx;o[i][1]=c[i][1]-my;}
  // sort
  for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)if(o[j][0]<o[i][0]||(o[j][0]==o[i][0]&&o[j][1]<o[i][1])){int a=o[i][0],b=o[i][1];o[i][0]=o[j][0];o[i][1]=o[j][1];o[j][0]=a;o[j][1]=b;}
}
static int keycmp(int a[7][2],int b[7][2]){for(int i=0;i<7;i++){if(a[i][0]!=b[i][0])return a[i][0]-b[i][0];if(a[i][1]!=b[i][1])return a[i][1]-b[i][1];}return 0;}
static void genShapes(){
  int cur[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int cand[8][7][2]; int nc=0;
  for(int r=0;r<4;r++){
    int t[7][2];
    for(int i=0;i<7;i++){t[i][0]=cur[i][1];t[i][1]=-cur[i][0];}
    memcpy(cur,t,sizeof(t));
    int o[7][2]; norm7(cur,o);
    int dup=0; for(int k=0;k<nc;k++)if(keycmp(cand[k],o)==0)dup=1;
    if(!dup){memcpy(cand[nc],o,sizeof(o));nc++;}
    int m[7][2]; for(int i=0;i<7;i++){m[i][0]=-cur[i][0];m[i][1]=cur[i][1];}
    norm7(m,o); dup=0; for(int k=0;k<nc;k++)if(keycmp(cand[k],o)==0)dup=1;
    if(!dup){memcpy(cand[nc],o,sizeof(o));nc++;}
  }
  nshapes=nc; memcpy(base,cand,sizeof(cand));
}
static int cmpplace(const void*a,const void*b){return *(const int*)a-*(const int*)b;}
static void genPlacements(){
  static int seen[MAXP][7]; int ns=0;
  nP=0;
  for(int s=0;s<nshapes;s++){
    int w=0,h=0;
    for(int i=0;i<7;i++){if(base[s][i][0]>w)w=base[s][i][0];if(base[s][i][1]>h)h=base[s][i][1];}
    for(int dx=0;dx+w<N;dx++)for(int dy=0;dy+h<N;dy++){
      int cells[7]; for(int i=0;i<7;i++)cells[i]=(base[s][i][1]+dy)*N+(base[s][i][0]+dx);
      qsort(cells,7,sizeof(int),cmpplace);
      int dup=0; for(int k=0;k<ns&&!dup;k++){int eq=1;for(int i=0;i<7;i++)if(seen[k][i]!=cells[i]){eq=0;break;}if(eq)dup=1;}
      if(dup)continue;
      memcpy(seen[ns],cells,sizeof(cells)); ns++;
      for(int i=0;i<7;i++)pcell[nP][i]=cells[i];
      // build row masks
      int rn=0;
      for(int i=0;i<7;i++){
        int y=cells[i]/N,x=cells[i]%N;
        int f=-1; for(int k=0;k<rn;k++)if(prow[nP][k]==y){f=k;break;}
        if(f<0){f=rn;rn++;prow[nP][f]=y;pmask[nP][f]=0;}
        pmask[nP][f]|=1ULL<<x;
      }
      prowN[nP]=rn;
      nP++;
    }
  }
  memset(cellPN,0,sizeof(cellPN));
  for(int p=0;p<nP;p++)for(int i=0;i<7;i++){int c=pcell[p][i];cellPL[c][cellPN[c]++]=p;}
}
static int fits(int p){
  for(int k=0;k<prowN[p];k++){if(cov[prow[p][k]]&pmask[p][k])return 0;}
  return 1;
}
static void place(int p){for(int k=0;k<prowN[p];k++)cov[prow[p][k]]|=pmask[p][k];}
static void unplace(int p){for(int k=0;k<prowN[p];k++)cov[prow[p][k]]&=~pmask[p][k];}
static int isFree(int c){int y=c/N,x=c%N;return !((cov[y]>>x)&1)&&!hole[c];}
static void record(){
  if(stackN>bestN){bestN=stackN;memcpy(bestSol,stackP,sizeof(int)*stackN);
    fprintf(stderr,"best %d (t=%.2f nodes=%lld)\n",bestN,elapsed(),nodes);}
}
static void dfs(int i,int holesleft){
  nodes++;
  if((nodes&65535)==0){ if(elapsed()>tlimit){stopFlag=1;return;} }
  int j=i; while(j<CELLS&&!isFree(j))j++;
  if(j>=CELLS){record();return;}
  int y=j/N,x=j%N;
  int np=cellPN[j];
  for(int t=0;t<np;t++){
    int p=cellPL[j][t];
    if(!fits(p))continue;
    place(p);stackP[stackN++]=p;
    record();
    dfs(j+1,holesleft);
    stackN--;unplace(p);
    if(stopFlag)return;
  }
  if(holesleft>0){
    hole[j]=1;dfs(j+1,holesleft-1);hole[j]=0;
  }
}
int main(int argc,char**argv){
  tlimit=argc>1?atof(argv[1]):10.0;
  int maxholes=argc>2?atoi(argv[2]):4;
  clock_gettime(CLOCK_MONOTONIC,&t0);
  genShapes(); genPlacements();
  fprintf(stderr,"shapes %d placements %d\n",nshapes,nP);
  memset(cov,0,sizeof(cov));memset(hole,0,sizeof(hole));
  stackN=0;bestN=0;
  dfs(0,maxholes);
  fprintf(stderr,"done nodes=%lld best=%d t=%.2f\n",nodes,bestN,elapsed());
  FILE*f=fopen("best_sol.txt","w");
  for(int k=0;k<bestN;k++){int p=bestSol[k];for(int i=0;i<7;i++){int c=pcell[p][i];fprintf(f,"%d %d ",c%N,c/N);}fprintf(f,"\n");}
  fclose(f);
  return 0;
}
