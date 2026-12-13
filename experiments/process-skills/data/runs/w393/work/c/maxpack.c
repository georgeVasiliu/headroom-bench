#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define MAXC 4096
static int W,H;
static unsigned long long cov[MAXC]; // bitmask rows: use 64-bit per row block
static int NB; // number of 64-bit words per board
static int sh[8][7][2]; static int ns;
static int pl[8][7]; static int npl; // placements: 7 cell indices
static int plmask[800000][8]; // not used
static int best; static int cur;
static double tlimit; static clock_t t0; static int timedout;
static int sol[2000], bestsol[2000], nsol;
static unsigned long long *Pmask; // placements bitmasks
static int NP;
static int getbit(unsigned long long*b,int i){return (b[i>>6]>>(i&63))&1;}
static void setbit(unsigned long long*b,int i){b[i>>6]|=1ULL<<(i&63);}
static void clrbit(unsigned long long*b,int i){b[i>>6]&=~(1ULL<<(i&63));}
static int plidx[800000][7];
static int cells[8][7];
static void rec(int ncov){
  if(cur>best){best=cur;memcpy(bestsol,sol,sizeof(int)*cur);}
  if(((double)(clock()-t0)/CLOCKS_PER_SEC)>tlimit){timedout=1;return;}
  // upper bound
  int rem=W*H-ncov; if(cur+rem/7<=best) return;
  // pick uncovered cell with fewest placements
  int bi=-1,bcnt=1<<30;
  for(int i=0;i<W*H;i++){ if(getbit(cov,i))continue; int cnt=0;
    for(int p=0;p<NP;p++){int ok=1;for(int j=0;j<7;j++)if(getbit(cov,plidx[p][j])){ok=0;break;}if(ok)cnt++;}
    if(cnt<bcnt){bcnt=cnt;bi=i;if(cnt<=1)break;}
  }
  if(bi<0){ // all covered
    if(cur>best){best=cur;memcpy(bestsol,sol,sizeof(int)*cur);} return;
  }
  if(bcnt==0){ return; }
  // branch: skip cell bi
  setbit(cov,bi);
  rec(ncov+1);
  clrbit(cov,bi);
  if(timedout) return;
  // branch: place pieces covering bi
  for(int p=0;p<NP;p++){
    int ok=1,has=0;for(int j=0;j<7;j++){if(plidx[p][j]==bi)has=1;if(getbit(cov,plidx[p][j])){ok=0;break;}}
    if(!ok||!has)continue;
    for(int j=0;j<7;j++)setbit(cov,plidx[p][j]);
    sol[cur++]=p;
    rec(ncov+7);
    cur--;
    for(int j=0;j<7;j++)clrbit(cov,plidx[p][j]);
    if(timedout) return;
  }
}
int P0[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
int main(int argc,char**argv){
  W=atoi(argv[1]);H=atoi(argv[2]);tlimit=argc>3?atof(argv[3]):10.0;
  NB=(W*H+63)/64;
  int cur2[7][2];for(int i=0;i<7;i++){cur2[i][0]=P0[i][0];cur2[i][1]=P0[i][1];}
  ns=0;
  for(int t=0;t<4;t++){
    int nx[7][2];for(int i=0;i<7;i++){nx[i][0]=cur2[i][1];nx[i][1]=-cur2[i][0];}
    memcpy(cur2,nx,sizeof(cur2));
    for(int refl=0;refl<2;refl++){
      int mnx=100,mny=100;int tmp[7][2];
      for(int i=0;i<7;i++){tmp[i][0]=refl?-cur2[i][0]:cur2[i][0];tmp[i][1]=cur2[i][1];if(tmp[i][0]<mnx)mnx=tmp[i][0];if(tmp[i][1]<mny)mny=tmp[i][1];}
      for(int i=0;i<7;i++){tmp[i][0]-=mnx;tmp[i][1]-=mny;}
      int dup=0;
      for(int s=0;s<ns;s++){int cnt=0;for(int i=0;i<7;i++)for(int j=0;j<7;j++)if(sh[s][i][0]==tmp[j][0]&&sh[s][i][1]==tmp[j][1])cnt++;if(cnt==7)dup=1;}
      if(!dup){for(int i=0;i<7;i++){sh[ns][i][0]=tmp[i][0];sh[ns][i][1]=tmp[i][1];}ns++;}
    }
  }
  NP=0;
  for(int s=0;s<ns;s++){
    int mw=0,mh=0;for(int i=0;i<7;i++){if(sh[s][i][0]>mw)mw=sh[s][i][0];if(sh[s][i][1]>mh)mh=sh[s][i][1];}
    for(int dx=0;dx+mw<W;dx++)for(int dy=0;dy+mh<H;dy++){
      for(int i=0;i<7;i++) plidx[NP][i]=(sh[s][i][0]+dx)*H+(sh[s][i][1]+dy);
      NP++;
    }
  }
  fprintf(stderr,"placements %d\n",NP);
  t0=clock();best=0;cur=0;timedout=0;
  memset(cov,0,sizeof(unsigned long long)*NB);
  rec(0);
  printf("MAX %dx%d = %d (upper %d) %s\n",W,H,best,(W*H)/7,timedout?"TIMEOUT":"");
  if(argc>4){
    for(int i=0;i<best;i++){for(int j=0;j<7;j++){int c=plidx[bestsol[i]][j];printf("%d %d ",c/H,c%H);}printf("\n");}
  }
  return 0;
}
