/* pack3: phase-searched periodic fill + LNS */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define W 47
#define H 47
#define NCELL (W*H)
#define MAXP 400
#define NW 16
#define RMAXC 1000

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
  printf("torus 7x14: %s %d\n", r?"TILED":"FAIL", tnsol);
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
/* region solver, arbitrary cell set */
static uint64_t rfull[NW];
static int rloc[NCELL];
static int rglob[RMAXC];
static int rn;
static int npl;
static int pcl[8000][7];
static int pshp[8000],pdx[8000],pdy[8000];
static int rcpl[RMAXC][400]; static int rcpln[RMAXC];
static int bestcnt, bestn, bestlist[400], curn, curlist[400];
static long long nodes, nodelim; static int trunc;

static void dfs(uint64_t occ[NW], int cnt, int freec){
  nodes++;
  if(nodes>nodelim){trunc=1;return;}
  if(cnt + freec/7 <= bestcnt) return;
  if(freec==0){ if(cnt>bestcnt){bestcnt=cnt;bestn=curn;memcpy(bestlist,curlist,sizeof(int)*curn);} return; }
  int f=-1;
  for(int w=0;w<NW;w++){uint64_t z=rfull[w]&~occ[w]; if(z){f=w*64+__builtin_ctzll(z);break;}}
  int nf=rcpln[f];
  for(int t=0;t<nf;t++){
    int p=rcpl[f][t];
    int ok=1;
    int*c=pcl[p];
    for(int i=0;i<7;i++) if(occ[c[i]>>6]>>(c[i]&63)&1){ok=0;break;}
    if(!ok)continue;
    for(int i=0;i<7;i++) occ[c[i]>>6]|=1ULL<<(c[i]&63);
    curlist[curn++]=p;
    dfs(occ,cnt+1,freec-7);
    curn--;
    for(int i=0;i<7;i++) occ[c[i]>>6]&=~(1ULL<<(c[i]&63));
    if(trunc)return;
  }
  occ[f>>6]|=1ULL<<(f&63);
  dfs(occ,cnt,freec-1);
  occ[f>>6]&=~(1ULL<<(f&63));
}

static int rmvList[MAXP], rmvN;
/* solve max packing on given cell set (all empty), fixed outside; returns pieces placed */
static int solve_cells(int *cells, int nc, long long limit){
  rn=nc;
  for(int w=0;w<NW;w++) rfull[w]=0;
  for(int i=0;i<NCELL;i++) rloc[i]=-1;
  for(int i=0;i<nc;i++){rglob[i]=cells[i]; rloc[cells[i]]=i; rfull[i>>6]|=1ULL<<(i&63);}
  /* enumerate placements inside region */
  npl=0;
  int xmin=999,xmax=-1,ymin=999,ymax=-1;
  for(int i=0;i<nc;i++){int x=rglob[i]%W,y=rglob[i]/W; if(x<xmin)xmin=x;if(x>xmax)xmax=x;if(y<ymin)ymin=y;if(y>ymax)ymax=y;}
  for(int s=0;s<nsh;s++){
    int mw=0,mh=0;
    for(int i=0;i<7;i++){if(shp[s][i][0]>mw)mw=shp[s][i][0];if(shp[s][i][1]>mh)mh=shp[s][i][1];}
    for(int dx=xmin-mw;dx<=xmax;dx++)for(int dy=ymin-mh;dy<=ymax;dy++){
      int ok=1;
      int loc[7];
      for(int i=0;i<7;i++){
        int x=shp[s][i][0]+dx,y=shp[s][i][1]+dy;
        if(x<0||x>=W||y<0||y>=H){ok=0;break;}
        int l=rloc[y*W+x]; if(l<0){ok=0;break;}
        loc[i]=l;
      }
      if(!ok)continue;
      if(npl>=8000)continue;
      for(int i=0;i<7;i++)pcl[npl][i]=loc[i];
      pshp[npl]=s;pdx[npl]=dx;pdy[npl]=dy;
      npl++;
    }
  }
  for(int i=0;i<nc;i++) rcpln[i]=0;
  for(int p=0;p<npl;p++)for(int i=0;i<7;i++){int l=pcl[p][i]; if(rcpln[l]<400) rcpl[ l ][rcpln[l]++]=p;}
  /* remove pieces hitting region */
  rmvN=0;
  for(int p=0;p<NP;p++){
    int s=PSH[p]; int hit=0;
    for(int i=0;i<7;i++){
      int x=shp[s][i][0]+PDX[p], y=shp[s][i][1]+PDY[p];
      if(rloc[y*W+x]>=0){hit=1;break;}
    }
    if(hit) rmvList[rmvN++]=p;
  }
  int oldcnt=rmvN;
  int oldsh[MAXP],olddx[MAXP],olddy[MAXP];
  char dead[MAXP]; memset(dead,0,sizeof(char)*NP);
  for(int i=0;i<rmvN;i++){oldsh[i]=PSH[rmvList[i]];olddx[i]=PDX[rmvList[i]];olddy[i]=PDY[rmvList[i]];dead[rmvList[i]]=1;}
  /* rebuild with kept pieces */
  int nsh2[MAXP],ndx2[MAXP],ndy2[MAXP],keep=0;
  for(int p=0;p<NP;p++) if(!dead[p]){nsh2[keep]=PSH[p];ndx2[keep]=PDX[p];ndy2[keep]=PDY[p];keep++;}
  NP=keep;
  for(int i=0;i<keep;i++){PSH[i]=nsh2[i];PDX[i]=ndx2[i];PDY[i]=ndy2[i];}
  for(int i=0;i<NCELL;i++) board[i]=-1;
  for(int p=0;p<NP;p++){int s=PSH[p];for(int i=0;i<7;i++)board[(shp[s][i][1]+PDY[p])*W+shp[s][i][0]+PDX[p]]=p;}
  bestcnt=0;bestn=0;curn=0;nodes=0;nodelim=limit;trunc=0;
  uint64_t occ[NW]; for(int w=0;w<NW;w++) occ[w]=0;
  dfs(occ,0,nc);
  if(bestcnt<oldcnt){
    for(int i=0;i<oldcnt;i++) addpiece(oldsh[i],olddx[i],olddy[i]);
    return 0;
  }
  for(int i=0;i<bestn;i++){int p=bestlist[i]; addpiece(pshp[p],pdx[p],pdy[p]);}
  return bestcnt-oldcnt;
}

static unsigned long long rngs=88172645463325252ULL;
static unsigned long long xr(){rngs^=rngs<<13;rngs^=rngs>>7;rngs^=rngs<<17;return rngs;}
static int mpsh[8000],mpdx[8000],mpdy[8000],nmp;
static int qpsh[8000],qpdx[8000],qpdy[8000],nqp;
static void applyT(int t,int*x,int*y){
  int a=*x,b=*y;
  switch(t){
    case 0:break; case 1:{*x=b;*y=-a;break;} case 2:{*x=-a;*y=-b;break;} case 3:{*x=-b;*y=a;break;}
    case 4:{*x=-a;*y=b;break;} case 5:{*x=a;*y=-b;break;} case 6:{*x=b;*y=a;break;} case 7:{*x=-b;*y=-a;break;}
  }
}
static int findshape(int c[7][2]){
  int mx=99,my=99;
  for(int i=0;i<7;i++){if(c[i][0]<mx)mx=c[i][0];if(c[i][1]<my)my=c[i][1];}
  int t[7][2];
  for(int i=0;i<7;i++){t[i][0]=c[i][0]-mx;t[i][1]=c[i][1]-my;}
  for(int s=0;s<nsh;s++){int ok=1;for(int i=0;i<7;i++){int f=0;for(int j=0;j<7;j++) if(shp[s][j][0]==t[i][0]&&shp[s][j][1]==t[i][1]){f=1;break;} if(!f){ok=0;break;}} if(ok)return s;}
  return -1;
}
int main(int argc,char**argv){
  double tlimit = argc>1?atof(argv[1]):30.0;
  if(argc>2) rngs = (unsigned long long)atoll(argv[2])*2654435761ULL+12345ULL;
  genshapes(); torus_solve();
  /* master plane pieces */
  nmp=0;
  for(int i=-6;i<=12;i++)for(int j=-4;j<=8;j++)for(int k=0;k<tnsol;k++){
    int s=tsol[k][0],dx=tsol[k][1]+i*TW,dy=tsol[k][2]+j*TH;
    if(dx<-40||dx>90||dy<-40||dy>90) continue;
    if(nmp>=8000) continue;
    mpsh[nmp]=s;mpdx[nmp]=dx;mpdy[nmp]=dy;nmp++;
  }
  int bestphase=-1; long long bestcov=-1;
  for(int t=0;t<8;t++){
    nqp=0;
    for(int k=0;k<nmp;k++){
      int s=mpsh[k]; int c[7][2];
      for(int i=0;i<7;i++){int x=shp[s][i][0]+mpdx[k],y=shp[s][i][1]+mpdy[k];applyT(t,&x,&y);c[i][0]=x;c[i][1]=y;}
      int ns=findshape(c);
      if(ns<0){printf("bad transform\n");return 1;}
      int mx=99,my=99; for(int i=0;i<7;i++){if(c[i][0]<mx)mx=c[i][0];if(c[i][1]<my)my=c[i][1];}
      if(nqp<8000){qpsh[nqp]=ns;qpdx[nqp]=mx;qpdy[nqp]=my;nqp++;}
    }
    for(int px=0;px<14;px++)for(int py=0;py<14;py++){
      long long cov=0;
      for(int k=0;k<nqp;k++){
        int dx=qpdx[k]+px, dy=qpdy[k]+py;
        int s=qpsh[k]; int mw=0,mh=0;
        for(int i=0;i<7;i++){if(shp[s][i][0]>mw)mw=shp[s][i][0];if(shp[s][i][1]>mh)mh=shp[s][i][1];}
        if(dx<0||dy<0||dx+mw>=W||dy+mh>=H) continue;
        cov+=7;
      }
      if(cov>bestcov){bestcov=cov;bestphase=t*1000+px*100+py;}
    }
  }
  int t=bestphase/1000,px=(bestphase/100)%10,py=bestphase%10;
  /* redo transform t and fill */
  nqp=0;
  for(int k=0;k<nmp;k++){
    int s=mpsh[k]; int c[7][2];
    for(int i=0;i<7;i++){int x=shp[s][i][0]+mpdx[k],y=shp[s][i][1]+mpdy[k];applyT(t,&x,&y);c[i][0]=x;c[i][1]=y;}
    int ns=findshape(c);
    int mx=99,my=99; for(int i=0;i<7;i++){if(c[i][0]<mx)mx=c[i][0];if(c[i][1]<my)my=c[i][1];}
    if(nqp<8000){qpsh[nqp]=ns;qpdx[nqp]=mx;qpdy[nqp]=my;nqp++;}
  }
  for(int i=0;i<NCELL;i++)board[i]=-1;
  for(int k=0;k<nqp;k++){
    int dx=qpdx[k]+px,dy=qpdy[k]+py,s=qpsh[k];int ok=1;
    for(int i=0;i<7;i++){int x=shp[s][i][0]+dx,y=shp[s][i][1]+dy;
      if(x<0||x>=W||y<0||y>=H){ok=0;break;} if(board[y*W+x]>=0){ok=0;break;}}
    if(ok) addpiece(s,dx,dy);
  }
  printf("best phase t=%d px=%d py=%d cov=%lld pieces=%d\n",t,px,py,bestcov,NP);
  /* randomized greedy fill */
  int order[NCELL]; for(int i=0;i<NCELL;i++)order[i]=i;
  for(int i=0;i<NCELL;i++){int j=xr()%NCELL;int tt=order[i];order[i]=order[j];order[j]=tt;}
  for(int oi=0;oi<NCELL;oi++){
    int y=order[oi]/W,x=order[oi]%W;
    if(board[y*W+x]>=0) continue;
    int cands[400],nc=0;
    for(int s=0;s<nsh;s++){
      int mw=0,mh=0;
      for(int i=0;i<7;i++){if(shp[s][i][0]>mw)mw=shp[s][i][0];if(shp[s][i][1]>mh)mh=shp[s][i][1];}
      for(int dx=x-mw;dx<=x;dx++)for(int dy=y-mh;dy<=y;dy++){
        int has=0; for(int i=0;i<7;i++) if(shp[s][i][0]+dx==x&&shp[s][i][1]+dy==y){has=1;break;}
        if(has&&canplace(s,dx,dy)&&nc<400) cands[nc++]=s*10000+(dx+50)*100+(dy+50);
      }
    }
    if(nc){int c=cands[xr()%nc]; addpiece(c/10000,(c/100)%100-50,c%100-50);}
  }
  printf("greedy: %d empty %d\n",NP,NCELL-NP*7);
  if(NP>bestScore){snapshot();savefile("/work/solution.txt");}
  fflush(stdout);
  clock_t t0=clock(); long long iters=0;
  int cells[RMAXC];
  while((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit){
    iters++;
    int ne=0; int ex[600],ey[600];
    for(int i=0;i<NCELL;i++) if(board[i]<0){ if(ne<600){ex[ne]=i%W;ey[ne]=i/W;} ne++;}
    int cx,cy;
    if(ne>0 && (xr()%100)<92){int k=xr()%(ne<600?ne:600);cx=ex[k];cy=ey[k];}
    else {cx=xr()%W;cy=xr()%H;}
    int w,h,x0,y0; unsigned long long rk=xr()%100;
    if(rk<16){ x0=0;w=W; h=4+(int)(xr()%4); y0=(int)(xr()%(unsigned)(H-h+1)); }
    else if(rk<32){ y0=0;h=H; w=4+(int)(xr()%4); x0=(int)(xr()%(unsigned)(W-w+1)); }
    else { w=5+(int)(xr()%8); h=5+(int)(xr()%8); x0=cx-(int)(xr()%w); y0=cy-(int)(xr()%h);
           if(x0<0)x0=0;if(y0<0)y0=0;if(x0+w>W)x0=W-w;if(y0+h>H)y0=H-h; }
    char inr[NCELL]; memset(inr,0,sizeof(inr));
    int nc=0;
    for(int y=y0;y<y0+h;y++)for(int x=x0;x<x0+w;x++){int c=y*W+x; if(!inr[c]){inr[c]=1;if(nc<RMAXC)cells[nc++]=c;}}
    for(int p=0;p<NP;p++){
      int s=PSH[p];int hit=0;
      for(int i=0;i<7;i++){int x=shp[s][i][0]+PDX[p],y=shp[s][i][1]+PDY[p]; if(x>=x0&&x<x0+w&&y>=y0&&y<y0+h){hit=1;break;}}
      if(hit) for(int i=0;i<7;i++){int c=(shp[s][i][1]+PDY[p])*W+shp[s][i][0]+PDX[p]; if(!inr[c]){inr[c]=1;if(nc<RMAXC)cells[nc++]=c;}}
    }
    if(nc>=RMAXC) continue;
    long long lim=2000+(long long)(xr()%40000)+250*(long long)nc;
    solve_cells(cells,nc,lim);
    if(NP>bestScore){snapshot();savefile("/work/solution.txt");printf("improve %d empty %d iter %lld\n",NP,NCELL-NP*7,iters);fflush(stdout);}
  }
  printf("final %d iters %lld\n",NP,iters);
  if(NP>bestScore){snapshot();savefile("/work/solution.txt");}
  return 0;
}
