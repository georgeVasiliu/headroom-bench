#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define W 47
#define H 47
#define N (W*H)
#define MAXPL 20000
#define MAXPC 400
#define MAXREG 4096

static int SH[8][7][2]; static int nsh=0;
static int PL[MAXPL][7]; static int npl=0;
static int PMINX[MAXPL],PMAXX[MAXPL],PMINY[MAXPL],PMAXY[MAXPL];
static int *bycell[N]; static int nby[N];

static int occ[N];              /* -1 free, -2 hole(blocked), >=0 placement id */
static int curP[MAXPC]; static int ncur=0;
static int bestP[MAXPC]; static int nbest=0;

static char reg[N];
static int regCells[MAXREG]; static int nreg=0;

static unsigned long rs=88172645463325252UL;
static inline unsigned long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }

static int WX0,WY0,WX1,WY1;
static int wBest, wNsel, wSel[MAXPC], wsBestSel[MAXPC];
static long nodes, nodeLim;

static void genshapes(void){
  int P0[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int cur[7][2]; memcpy(cur,P0,sizeof P0); nsh=0;
  for(int r=0;r<4;r++){
    for(int f=0;f<2;f++){
      int t[7][2];
      for(int i=0;i<7;i++){t[i][0]=cur[i][0];t[i][1]=cur[i][1];}
      if(f)for(int i=0;i<7;i++)t[i][0]=-t[i][0];
      int mnx=999,mny=999;
      for(int i=0;i<7;i++){if(t[i][0]<mnx)mnx=t[i][0];if(t[i][1]<mny)mny=t[i][1];}
      for(int i=0;i<7;i++){t[i][0]-=mnx;t[i][1]-=mny;}
      for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)
        if(t[j][0]<t[i][0]||(t[j][0]==t[i][0]&&t[j][1]<t[i][1])){
          int a=t[i][0],b=t[i][1];t[i][0]=t[j][0];t[i][1]=t[j][1];t[j][0]=a;t[j][1]=b;}
      int dup=0;
      for(int k=0;k<nsh;k++){int same=1;
        for(int i=0;i<7;i++)if(SH[k][i][0]!=t[i][0]||SH[k][i][1]!=t[i][1]){same=0;break;}
        if(same){dup=1;break;}}
      if(!dup){for(int i=0;i<7;i++){SH[nsh][i][0]=t[i][0];SH[nsh][i][1]=t[i][1];}nsh++;}
    }
    for(int i=0;i<7;i++){int x=cur[i][0],y=cur[i][1];cur[i][0]=y;cur[i][1]=-x;}
  }
}

static void buildpl(void){
  npl=0;
  for(int s=0;s<nsh;s++){
    int w=0,h=0;
    for(int i=0;i<7;i++){if(SH[s][i][0]>w)w=SH[s][i][0];if(SH[s][i][1]>h)h=SH[s][i][1];}
    w++;h++;
    for(int ox=0;ox+w<=W;ox++)for(int oy=0;oy+h<=H;oy++){
      int mnx=999,mny=999,mxx=-1,mxy=-1;
      for(int i=0;i<7;i++){
        int x=ox+SH[s][i][0], y=oy+SH[s][i][1];
        PL[npl][i]=y*W+x;
        if(x<mnx)mnx=x; if(x>mxx)mxx=x; if(y<mny)mny=y; if(y>mxy)mxy=y;
      }
      PMINX[npl]=mnx;PMAXX[npl]=mxx;PMINY[npl]=mny;PMAXY[npl]=mxy;
      npl++;
    }
  }
  for(int c=0;c<N;c++)nby[c]=0;
  for(int p=0;p<npl;p++)for(int i=0;i<7;i++)nby[PL[p][i]]++;
  for(int c=0;c<N;c++)bycell[c]=(int*)malloc(sizeof(int)*(nby[c]+1));
  int *fc=(int*)calloc(N,sizeof(int));
  for(int p=0;p<npl;p++)for(int i=0;i<7;i++){int c=PL[p][i];bycell[c][fc[c]++]=p;}
  free(fc);
}

static inline void placeP(int p){ for(int k=0;k<7;k++)occ[PL[p][k]]=p; curP[ncur++]=p; }
static inline void removeAt(int idx){
  int p=curP[idx];
  for(int k=0;k<7;k++)occ[PL[p][k]]=-1;
  curP[idx]=curP[--ncur];
}

static int nfree=0; static int freeList[N];

static void gatherFree(void){
  nfree=0;
  for(int c=0;c<N;c++) if(occ[c]==-1) freeList[nfree++]=c;
}

/* ---------- exact window solve (max pieces) ---------- */
static void wrec(int startIdx,int cnt,int rem){
  if(cnt + rem/7 <= wBest) return;
  if(++nodes>nodeLim) return;
  int i=startIdx,c=-1;
  while(i<nreg){ int cc=regCells[i]; if(occ[cc]==-1){ c=cc; break;} i++; }
  if(c<0){ if(cnt>wBest){ wBest=cnt; for(int k=0;k<wNsel;k++) wsBestSel[k]=wSel[k]; } return; }
  int cand[300],nc=0;
  for(int j=0;j<nby[c];j++){
    int p=bycell[c][j];
    if(PMINX[p]<WX0||PMAXX[p]>WX1||PMINY[p]<WY0||PMAXY[p]>WY1) continue;
    int ok=1;
    for(int k=0;k<7;k++){ int q=PL[p][k]; if(!reg[q]||occ[q]>=0){ok=0;break;} }
    if(ok) cand[nc++]=p;
  }
  for(int a=nc-1;a>0;a--){ int b=(int)(rnd()%(unsigned long)(a+1)); int t=cand[a];cand[a]=cand[b];cand[b]=t; }
  for(int a=0;a<nc;a++){
    int p=cand[a];
    for(int k=0;k<7;k++)occ[PL[p][k]]=p;
    wSel[wNsel++]=p;
    wrec(i+1,cnt+1,rem-7);
    wNsel--;
    for(int k=0;k<7;k++)occ[PL[p][k]]=-1;
    if(nodes>nodeLim) return;
  }
  occ[c]=-2;
  wrec(i+1,cnt,rem-1);
  occ[c]=-1;
}

static void clearReg(void){ for(int i=0;i<nreg;i++) reg[regCells[i]]=0; nreg=0; }

static void saveBest(const char*path){
  FILE*f=fopen(path,"w");
  if(!f)return;
  for(int i=0;i<nbest;i++){
    int p=bestP[i];
    for(int k=0;k<7;k++){
      int q=PL[p][k];
      fprintf(f,"%d %d",q%W,q/W);
      if(k<6)fputc(' ',f);
    }
    fputc('\n',f);
  }
  fclose(f);
}

static int selfcheck(void){
  static int cnt[N];
  memset(cnt,0,sizeof cnt);
  for(int i=0;i<nbest;i++){
    int p=bestP[i];
    for(int k=0;k<7;k++){ int q=PL[p][k]; if(q<0||q>=N)return 0; cnt[q]++; }
  }
  for(int c=0;c<N;c++) if(cnt[c]>1) return 0;
  return 1;
}

int main(int argc,char**argv){
  double Tlim = argc>1?atof(argv[1]):17.0;
  long seed = argc>2?atol(argv[2]):12345;
  rs = 88172645463325252UL ^ (unsigned long)(seed*2654435761UL+1);
  clock_t t0=clock();
  genshapes(); buildpl();
  for(int c=0;c<N;c++){occ[c]=-1;reg[c]=0;}
  /* ---- MRV greedy initial fill ---- */
  ncur=0;
  for(;;){
    int bc=-1,bcn=1<<30;
    for(int c=0;c<N;c++){
      if(occ[c]!=-1)continue;
      int k2=0;
      for(int j=0;j<nby[c];j++){
        int p=bycell[c][j];int ok=1;
        for(int k=0;k<7;k++) if(occ[PL[p][k]]>=0){ok=0;break;}
        if(ok)k2++;
      }
      if(k2==0){ if(bc<0){bc=c;bcn=0;} continue; }
      if(k2<bcn){bcn=k2;bc=c;if(k2==1)break;}
    }
    if(bc<0)break;
    if(bcn==0){ occ[bc]=-2; continue; }
    int cand[300],nc=0;
    for(int j=0;j<nby[bc];j++){
      int p=bycell[bc][j];int ok=1;
      for(int k=0;k<7;k++) if(occ[PL[p][k]]>=0){ok=0;break;}
      if(ok)cand[nc++]=p;
    }
    placeP(cand[rnd()%(unsigned long)nc]);
  }
  nbest=ncur; memcpy(bestP,curP,sizeof(int)*ncur);
  fprintf(stderr,"greedy: %d  (%.2fs)\n",nbest,(double)(clock()-t0)/CLOCKS_PER_SEC);
  saveBest("/work/best.txt");

  /* ---- LNS ---- */
  long iters=0, acc=0, imp=0;
  while(((double)(clock()-t0)/CLOCKS_PER_SEC) < Tlim){
    gatherFree();
    int ww=7+(int)(rnd()%8), wh=7+(int)(rnd()%8);
    int wx0,wy0;
    if(nfree>0 && (rnd()%5)!=0){
      int c=freeList[rnd()%(unsigned long)nfree];
      int cx=c%W, cy=c/W;
      wx0=cx-ww/2; wy0=cy-wh/2;
      if(wx0<0)wx0=0; if(wy0<0)wy0=0;
      if(wx0>W-ww)wx0=W-ww; if(wy0>H-wh)wy0=H-wh;
    } else {
      wx0=(int)(rnd()%(unsigned long)(W-ww+1));
      wy0=(int)(rnd()%(unsigned long)(H-wh+1));
    }
    WX0=wx0; WY0=wy0; WX1=wx0+ww-1; WY1=wy0+wh-1;
    nreg=0;
    for(int y=WY0;y<=WY1;y++)for(int x=WX0;x<=WX1;x++){ int c=y*W+x; if(!reg[c]){reg[c]=1;regCells[nreg++]=c;} }
    int remList[MAXPC]; int nrem=0;
    for(int i=ncur-1;i>=0;i--){
      int p=curP[i];
      if(PMAXX[p]<WX0||PMINX[p]>WX1||PMAXY[p]<WY0||PMINY[p]>WY1) continue;
      for(int k=0;k<7;k++){ int q=PL[p][k]; if(!reg[q]){reg[q]=1;regCells[nreg++]=q;} }
      remList[nrem++]=p;
      removeAt(i);
    }
    if(nreg>MAXREG){ /* safety */ }
    wBest=nrem-1; wNsel=0; nodes=0;
    nodeLim = 400 + 30*nrem;
    if(nodeLim>20000) nodeLim=20000;
    wrec(0,0,nreg);
    iters++;
    int doApply=0;
    if(wBest>nrem-1 && wNsel>0) doApply=1;
    if(doApply){
      acc++;
      for(int i=0;i<wNsel;i++) placeP(wsBestSel[i]);
      if(ncur>nbest){ nbest=ncur; memcpy(bestP,curP,sizeof(int)*ncur); saveBest("/work/best.txt"); imp++; }
    } else {
      for(int i=0;i<nrem;i++) placeP(remList[i]);
    }
    clearReg();
  }
  fprintf(stderr,"lns: iters=%ld acc=%ld imp=%ld  ncur=%d nbest=%d (%.2fs)\n",
          iters,acc,imp,ncur,nbest,(double)(clock()-t0)/CLOCKS_PER_SEC);

  /* ---- final polish: greedy scan-order fill on remaining holes ---- */
  for(int pass=0;pass<3;pass++){
    int changed=0;
    for(int c=0;c<N;c++){
      if(occ[c]!=-1)continue;
      int cand[300],nc=0;
      for(int j=0;j<nby[c];j++){
        int p=bycell[c][j];int ok=1;
        for(int k=0;k<7;k++) if(occ[PL[p][k]]>=0){ok=0;break;}
        if(ok)cand[nc++]=p;
      }
      if(nc){ placeP(cand[rnd()%(unsigned long)nc]); changed=1; }
    }
    if(!changed)break;
  }
  if(ncur>nbest){ nbest=ncur; memcpy(bestP,curP,sizeof(int)*ncur); }
  saveBest("/work/best.txt");
  printf("FINAL %d selfcheck=%d\n",nbest,selfcheck());
  fprintf(stderr,"total %.2fs\n",(double)(clock()-t0)/CLOCKS_PER_SEC);
  return 0;
}
