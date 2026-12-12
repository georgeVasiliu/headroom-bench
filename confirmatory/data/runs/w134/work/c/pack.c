#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define W 47
#define H 47
#define NCELL (W*H)
#define MAXP 400

static int nsh=0, shp[8][7][2];
static void addshape(int c[7][2]){
  int mx=99,my=99;
  for(int i=0;i<7;i++){if(c[i][0]<mx)mx=c[i][0];if(c[i][1]<my)my=c[i][1];}
  int t[7][2];
  for(int i=0;i<7;i++){t[i][0]=c[i][0]-mx;t[i][1]=c[i][1]-my;}
  for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)if(t[j][0]<t[i][0]||(t[j][0]==t[i][0]&&t[j][1]<t[i][1])){int a=t[i][0];t[i][0]=t[j][0];t[j][0]=a;a=t[i][1];t[i][1]=t[j][1];t[j][1]=a;}
  for(int s=0;s<nsh;s++){int same=1;for(int i=0;i<7;i++)if(shp[s][i][0]!=t[i][0]||shp[s][i][1]!=t[i][1])same=0;if(same)return;}
  for(int i=0;i<7;i++){shp[nsh][i][0]=t[i][0];shp[nsh][i][1]=t[i][1];}
  nsh++;
}
static void genshapes(){
  int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int cur[7][2];for(int i=0;i<7;i++){cur[i][0]=P[i][0];cur[i][1]=P[i][1];}
  for(int r=0;r<4;r++){int nx[7][2];for(int i=0;i<7;i++){nx[i][0]=cur[i][1];nx[i][1]=-cur[i][0];}
    for(int i=0;i<7;i++){cur[i][0]=nx[i][0];cur[i][1]=nx[i][1];}
    addshape(cur);int m[7][2];for(int i=0;i<7;i++){m[i][0]=-cur[i][0];m[i][1]=cur[i][1];}addshape(m);}
}

/* torus 7x14 */
#define TW 7
#define TH 14
#define TN (TW*TH)
static int tst[TN];
static int tsol[TN/7][3], tnsol=0;
static int tpl[8*TW*TH][3], tplcell[8*TW*TH][7], ntpl;
static int tcellpl[TN][2000], tcellpln[TN];
static int tdfs(void){
  int f=-1; for(int i=0;i<TN;i++) if(!tst[i]){f=i;break;}
  if(f<0) return 1;
  for(int t=0;t<tcellpln[f];t++){
    int p=tcellpl[f][t]; int ok=1;
    for(int i=0;i<7;i++) if(tst[tplcell[p][i]]){ok=0;break;}
    if(!ok) continue;
    for(int i=0;i<7;i++) tst[tplcell[p][i]]=1;
    tsol[tnsol][0]=tpl[p][0];tsol[tnsol][1]=tpl[p][1];tsol[tnsol][2]=tpl[p][2];tnsol++;
    int r=tdfs(); if(r) return r;
    tnsol--; for(int i=0;i<7;i++) tst[tplcell[p][i]]=0;
  }
  return 0;
}
static void torus_solve(){
  ntpl=0;
  for(int s=0;s<nsh;s++){
    int mw=0,mh=0;
    for(int i=0;i<7;i++){if(shp[s][i][0]>mw)mw=shp[s][i][0];if(shp[s][i][1]>mh)mh=shp[s][i][1];}
    for(int dx=0;dx<TW;dx++)for(int dy=0;dy<TH;dy++){
      int cells[7],ok=1;
      for(int i=0;i<7;i++){int x=(shp[s][i][0]+dx)%TW,y=(shp[s][i][1]+dy)%TH;cells[i]=y*TW+x;}
      for(int i=0;i<7&&ok;i++)for(int j=i+1;j<7;j++)if(cells[i]==cells[j]){ok=0;break;}
      if(!ok)continue;
      tpl[ntpl][0]=s;tpl[ntpl][1]=dx;tpl[ntpl][2]=dy;
      for(int i=0;i<7;i++)tplcell[ntpl][i]=cells[i];
      ntpl++;
    }
  }
  for(int i=0;i<TN;i++)tcellpln[i]=0;
  for(int p=0;p<ntpl;p++)for(int i=0;i<7;i++)tcellpl[tplcell[p][i]][tcellpln[tplcell[p][i]]++]=p;
  memset(tst,0,sizeof(int)*TN); tnsol=0;
  int r=tdfs();
  printf("torus 7x14: %s, %d pieces\n", r?"TILED":"FAIL", tnsol);
}

/* board */
static int board[NCELL];
static int PSH[MAXP], PDX[MAXP], PDY[MAXP], NP=0;
static int bPSH[MAXP],bPDX[MAXP],bPDY[MAXP],bNP=0,bestScore=0;

static int canplace(int shape,int dx,int dy){
  for(int i=0;i<7;i++){int x=shp[shape][i][0]+dx,y=shp[shape][i][1]+dy;
    if(x<0||x>=W||y<0||y>=H) return 0;
    if(board[y*W+x]>=0) return 0;}
  return 1;
}
static void addpiece(int shape,int dx,int dy){
  for(int i=0;i<7;i++){int x=shp[shape][i][0]+dx,y=shp[shape][i][1]+dy;board[y*W+x]=NP;}
  PSH[NP]=shape;PDX[NP]=dx;PDY[NP]=dy;NP++;
}
static void delpiece(int p){
  int s=PSH[p];
  for(int i=0;i<7;i++){int x=shp[s][i][0]+PDX[p],y=shp[s][i][1]+PDY[p];board[y*W+x]=-1;}
}
static void savefile(const char*path){
  FILE*f=fopen(path,"w");
  for(int p=0;p<bNP;p++)for(int i=0;i<7;i++){
      int x=shp[bPSH[p]][i][0]+bPDX[p], y=shp[bPSH[p]][i][1]+bPDY[p];
      fprintf(f,"%d %d%s",x,y,i<6?" ":"\n");
  }
  fclose(f);
}
static void snapshot(){
  bNP=NP; for(int i=0;i<NP;i++){bPSH[i]=PSH[i];bPDX[i]=PDX[i];bPDY[i]=PDY[i];}
  bestScore=NP;
}

/* region solver */
static int rx0,ry0,rw,rh;
static uint64_t pmask[4000][4];
static int pshp[4000],pdx[4000],pdy[4000];
static int rpn;
static int rcpl[256][700], rcpln[256];
static uint64_t bestUsed[4]; static int bestCnt; static int bestList[300],nbestList;
static int curList[300], ncurList;
static long long rnodes, rnodelimit;
static uint64_t fullMask[4];
static int truncated;

static void dfs_region(uint64_t occ[4], int cnt){
  rnodes++;
  if(rnodes>rnodelimit){truncated=1;return;}
  int freec=0;
  for(int w=0;w<4;w++) freec += __builtin_popcountll(fullMask[w] & ~occ[w]);
  if(cnt + freec/7 <= bestCnt) return;
  if(freec==0){ if(cnt>bestCnt){bestCnt=cnt; nbestList=ncurList; memcpy(bestList,curList,sizeof(int)*ncurList);} return; }
  int f=-1;
  for(int w=0;w<4;w++){ uint64_t z = fullMask[w] & ~occ[w]; if(z){ f=w*64+__builtin_ctzll(z); break; } }
  for(int t=0;t<rcpln[f];t++){
    int p=rcpl[f][t];
    int ok=1;
    for(int w=0;w<4;w++) if(pmask[p][w] & occ[w]){ok=0;break;}
    if(!ok) continue;
    for(int w=0;w<4;w++) occ[w]|=pmask[p][w];
    curList[ncurList++]=p;
    dfs_region(occ,cnt+1);
    ncurList--;
    for(int w=0;w<4;w++) occ[w]&=~pmask[p][w];
    if(truncated) return;
  }
  uint64_t o2[4]; memcpy(o2,occ,sizeof(o2));
  o2[f>>6] |= (1ULL<<(f&63));
  dfs_region(o2,cnt);
}

static void build_region_placements(){
  rpn=0;
  int nc=rw*rh;
  for(int w=0;w<4;w++) fullMask[w]=0;
  for(int i=0;i<nc;i++) fullMask[i>>6] |= (1ULL<<(i&63));
  for(int s=0;s<nsh;s++){
    int mw=0,mh=0;
    for(int i=0;i<7;i++){if(shp[s][i][0]>mw)mw=shp[s][i][0];if(shp[s][i][1]>mh)mh=shp[s][i][1];}
    for(int dx=0;dx+mw<rw;dx++)for(int dy=0;dy+mh<rh;dy++){
      if(rpn>=4000) return;
      for(int w=0;w<4;w++) pmask[rpn][w]=0;
      for(int i=0;i<7;i++){
        int li=(shp[s][i][1]+dy)*rw+(shp[s][i][0]+dx);
        pmask[rpn][li>>6] |= (1ULL<<(li&63));
      }
      pshp[rpn]=s;pdx[rpn]=dx;pdy[rpn]=dy;
      rpn++;
    }
  }
  for(int i=0;i<nc;i++) rcpln[i]=0;
  for(int p=0;p<rpn;p++)for(int w=0;w<4;w++){
    uint64_t m=pmask[p][w];
    while(m){ int b=__builtin_ctzll(m); m&=m-1; int li=w*64+b; rcpl[li][rcpln[li]++]=p; }
  }
}

static int rmvList[MAXP], rmvN;

static int solve_region(int x0,int y0,int w,int h,long long limit){
  rx0=x0;ry0=y0;rw=w;rh=h;
  build_region_placements();
  rmvN=0;
  for(int p=0;p<NP;p++){
    int s=PSH[p]; int hit=0;
    for(int i=0;i<7;i++){
      int x=shp[s][i][0]+PDX[p], y=shp[s][i][1]+PDY[p];
      if(x>=x0&&x<x0+w&&y>=y0&&y<y0+h){hit=1;break;}
    }
    if(hit) rmvList[rmvN++]=p;
  }
  int oldcnt=rmvN;
  int oldsh[MAXP],olddx[MAXP],olddy[MAXP];
  for(int i=0;i<rmvN;i++){oldsh[i]=PSH[rmvList[i]];olddx[i]=PDX[rmvList[i]];olddy[i]=PDY[rmvList[i]];delpiece(rmvList[i]);}
  /* compact piece arrays: rebuild NP by keeping non-removed */
  int keep=0;
  int nsh2[MAXP],ndx2[MAXP],ndy2[MAXP];
  char dead[MAXP]; memset(dead,0,sizeof(dead));
  for(int i=0;i<rmvN;i++) dead[rmvList[i]]=1;
  for(int p=0;p<NP;p++) if(!dead[p]){nsh2[keep]=PSH[p];ndx2[keep]=PDX[p];ndy2[keep]=PDY[p];keep++;}
  bestCnt=0;nbestList=0;ncurList=0;rnodes=0;rnodelimit=limit;truncated=0;
  uint64_t occ[4]={0,0,0,0};
  dfs_region(occ,0);
  if(bestCnt>=oldcnt){
    /* install new pieces, update board piece ids */
    NP=keep;
    for(int i=0;i<keep;i++){PSH[i]=nsh2[i];PDX[i]=ndx2[i];PDY[i]=ndy2[i];}
    /* rebuild board for kept pieces */
    for(int i=0;i<NCELL;i++) board[i]=-1;
    for(int p=0;p<NP;p++){int s=PSH[p];for(int i=0;i<7;i++)board[(shp[s][i][1]+PDY[p])*W+shp[s][i][0]+PDX[p]]=p;}
    for(int i=0;i<nbestList;i++){
      int p=bestList[i];
      addpiece(pshp[p],pdx[p]+x0,pdy[p]+y0);
    }
    return bestCnt-oldcnt;
  } else {
    /* restore: board for kept pieces already ok; re-add removed */
    NP=keep;
    for(int i=0;i<keep;i++){PSH[i]=nsh2[i];PDX[i]=ndx2[i];PDY[i]=ndy2[i];}
    for(int i=0;i<NCELL;i++) board[i]=-1;
    for(int p=0;p<NP;p++){int s=PSH[p];for(int i=0;i<7;i++)board[(shp[s][i][1]+PDY[p])*W+shp[s][i][0]+PDX[p]]=p;}
    for(int i=0;i<oldcnt;i++) addpiece(oldsh[i],olddx[i],olddy[i]);
    return 0;
  }
}

static unsigned long long rngs=88172645463325252ULL;
static unsigned long long xr(){rngs^=rngs<<13;rngs^=rngs>>7;rngs^=rngs<<17;return rngs;}

int main(int argc,char**argv){
  double tlimit = argc>1?atof(argv[1]):30.0;
  genshapes();
  torus_solve();
  for(int i=0;i<NCELL;i++)board[i]=-1;
  /* replicate tiling over board */
  for(int i=-1;i<=7;i++)for(int j=-1;j<=4;j++)for(int k=0;k<tnsol;k++){
    int s=tsol[k][0],dx=tsol[k][1]+i*TW,dy=tsol[k][2]+j*TH;
    int ok=1;
    for(int t=0;t<7;t++){int x=shp[s][t][0]+dx,y=shp[s][t][1]+dy;
      if(x<0||x>=W||y<0||y>=H){ok=0;break;}
      if(board[y*W+x]>=0){ok=0;break;}}
    if(ok) addpiece(s,dx,dy);
  }
  printf("after periodic fill: %d pieces, empty %d\n",NP,NCELL-NP*7);
  snapshot();
  /* greedy fill */
  for(int y=0;y<H;y++)for(int x=0;x<W;x++){
    if(board[y*W+x]>=0) continue;
    int cands[600],nc=0;
    for(int s=0;s<nsh;s++){
      int mw=0,mh=0;
      for(int i=0;i<7;i++){if(shp[s][i][0]>mw)mw=shp[s][i][0];if(shp[s][i][1]>mh)mh=shp[s][i][1];}
      for(int dx=x-mw;dx<=x;dx++)for(int dy=y-mh;dy<=y;dy++){
        if(canplace(s,dx,dy)){ int has=0; for(int i=0;i<7;i++) if(shp[s][i][0]+dx==x&&shp[s][i][1]+dy==y){has=1;break;} if(has&&nc<600)cands[nc++]=s*10000+(dx+50)*100+(dy+50);}
      }
    }
    if(nc){ int c=cands[xr()%nc]; int s=c/10000, dx=(c/100)%100-50, dy=c%100-50; addpiece(s,dx,dy);}
  }
  printf("after greedy: %d pieces, empty %d\n",NP,NCELL-NP*7);
  if(NP>bestScore){snapshot();savefile("/work/solution.txt");}
  fflush(stdout);

  clock_t t0=clock();
  long long iters=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit){
    iters++;
    /* pick region: bias to empty cells */
    int ex[400],ey[400],ne=0;
    for(int i=0;i<NCELL;i++) if(board[i]<0){ex[ne]=i%W;ey[ne]=i/W;ne++;}
    int cx,cy;
    if(ne>0 && (xr()%100)<85){int k=xr()%ne;cx=ex[k];cy=ey[k];}
    else {cx=xr()%W;cy=xr()%H;}
    int w=(xr()%8)+7, h=(xr()%8)+7;
    if(w>15)w=15; if(h>15)h=15;
    int x0=cx - (int)(xr()%w); int y0=cy - (int)(xr()%h);
    if(x0<0)x0=0; if(y0<0)y0=0; if(x0+w>W)x0=W-w; if(y0+h>H)y0=H-h;
    if(x0<0)x0=0; if(y0<0)y0=0;
    long long lim = 20000 + (xr()%80000);
    solve_region(x0,y0,w,h,lim);
    if(NP>bestScore){snapshot();savefile("/work/solution.txt");printf("improve %d (empty %d) iter %lld\n",NP,NCELL-NP*7,iters);fflush(stdout);}
  }
  printf("final %d iters=%lld\n",NP,iters);
  return 0;
}
