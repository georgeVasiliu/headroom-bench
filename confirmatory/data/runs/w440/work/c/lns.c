#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define CELLS 2209
#define MAXP 30000
#define MAXL 90
#define MAXPC 400

static int rcx[MAXP][7], rcy[MAXP][7];
static int cellCnt[CELLS];
static int cellRows[CELLS][MAXL];
static int nP=0;

static int occ[CELLS];             /* 0 free, else piece index+1 */
static int pcell[MAXPC][7];        /* global cell index of each placed piece */
static int nPieces=0;
static int bestN=0;
static int bestP[MAXPC][7];

static unsigned long long rngs=88172645463325252ULL;
static unsigned long long xr(void){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return rngs; }
static int rnd(int n){ return (int)(xr()%(unsigned)n); }

/* ---------------- window structures ---------------- */
#define WS 18
static int WX,WY,WW,WH;
static int lcov[WS*WS];
static int lfree[WS*WS];
static int lpc[4000][7];
static int lpl[WS*WS][MAXL];
static int lplCnt[WS*WS];
static int nLP;
static int lsol[64][7]; static int lnsol;
static int ltmp[64][7]; static int lntmp;

static void buildwin(void){
  int wc=WW*WH;
  for(int i=0;i<wc;i++){ lplCnt[i]=0; }
  nLP=0;
  for(int p=0;p<nP;p++){
    int ok=1;
    for(int j=0;j<7;j++){
      int x=rcx[p][j], y=rcy[p][j];
      if(x<WX||x>=WX+WW||y<WY||y>=WY+WH){ ok=0; break; }
    }
    if(!ok) continue;
    if(nLP>=4000) break;
    for(int j=0;j<7;j++){
      int x=rcx[p][j]-WX, y=rcy[p][j]-WY;
      lpc[nLP][j]=y*WW+x;
    }
    for(int j=0;j<7;j++){
      int c=lpc[nLP][j];
      if(lplCnt[c]<MAXL) lpl[c][lplCnt[c]++]=nLP;
    }
    nLP++;
  }
}

/* one randomized greedy fill of the window */
static void fillwin(void){
  int wc=WW*WH;
  for(int i=0;i<wc;i++){ lcov[i]=0; lfree[i]=1; }
  lnsol=0;
  for(;;){
    int best=-1,bestk=1000000,ties=0;
    for(int i=0;i<wc;i++){
      if(!lfree[i]||lcov[i]) continue;
      int k=0;
      for(int t=0;t<lplCnt[i];t++){
        int p=lpl[i][t]; int ok=1;
        for(int j=0;j<7;j++){ if(lcov[lpc[p][j]]){ok=0;break;} }
        if(ok)k++;
      }
      if(k<bestk){ bestk=k; best=i; ties=1; }
      else if(k==bestk){ ties++; if(rnd(ties)==0) best=i; }
    }
    if(best<0) break;
    if(bestk==0){ lfree[best]=0; continue; }
    /* collect available placements covering best, choose random */
    int cand[64], nc=0;
    for(int t=0;t<lplCnt[best];t++){
      int p=lpl[best][t]; int ok=1;
      for(int j=0;j<7;j++){ if(lcov[lpc[p][j]]){ok=0;break;} }
      if(ok){ if(nc<64) cand[nc++]=p; }
    }
    if(nc==0){ lfree[best]=0; continue; }
    int p=cand[rnd(nc)];
    for(int j=0;j<7;j++) lcov[lpc[p][j]]=1;
    if(lnsol<64){ for(int j=0;j<7;j++){ int c=lpc[p][j]; lsol[lnsol][j]=(WY+c/WW)*N+(WX+c%WW); } lnsol++; }
  }
}

static void save(void){
  FILE*f=fopen("/work/solution.txt","w");
  if(!f) return;
  for(int i=0;i<bestN;i++){
    int *c=bestP[i];
    fprintf(f,"%d %d %d %d %d %d %d %d %d %d %d %d %d %d\n",
      c[0]%N,c[0]/N,c[1]%N,c[1]/N,c[2]%N,c[2]/N,c[3]%N,c[3]/N,
      c[4]%N,c[4]/N,c[5]%N,c[5]/N,c[6]%N,c[6]/N);
  }
  fclose(f);
}

static void normshape(int cells[7][2], int out[7][2]){
  int mx=1000000,my=1000000;
  for(int i=0;i<7;i++){ if(cells[i][0]<mx)mx=cells[i][0]; if(cells[i][1]<my)my=cells[i][1]; }
  for(int i=0;i<7;i++){ out[i][0]=cells[i][0]-mx; out[i][1]=cells[i][1]-my; }
  for(int i=0;i<7;i++)for(int j=i+1;j<7;j++) if(out[j][0]<out[i][0]||(out[j][0]==out[i][0]&&out[j][1]<out[i][1])){int t=out[i][0];out[i][0]=out[j][0];out[j][0]=t;t=out[i][1];out[i][1]=out[j][1];out[j][1]=t;}
}
static int same(int a[7][2],int b[7][2]){for(int i=0;i<7;i++) if(a[i][0]!=b[i][0]||a[i][1]!=b[i][1]) return 0; return 1;}

/* whole board MRV greedy */
static void initgreedy(void){
  memset(occ,0,sizeof(occ)); nPieces=0;
  for(;;){
    int best=-1,bestk=1000000,ties=0;
    for(int c=0;c<CELLS;c++){
      if(occ[c]) continue;
      int k=0;
      for(int t=0;t<cellCnt[c];t++){
        int p=cellRows[c][t]; int ok=1;
        for(int j=0;j<7;j++){ if(occ[rcx[p][j]*N+rcy[p][j]]){ok=0;break;} }
        if(ok)k++;
      }
      if(k<bestk){bestk=k;best=c;ties=1;}
      else if(k==bestk){ties++; if(rnd(ties)==0) best=c;}
    }
    if(best<0) break;
    if(bestk==0){ occ[best]=-1; continue; }  /* -1 marks dead */
    int cand[64],nc=0;
    for(int t=0;t<cellCnt[best];t++){
      int p=cellRows[best][t]; int ok=1;
      for(int j=0;j<7;j++){ if(occ[rcx[p][j]*N+rcy[p][j]]){ok=0;break;} }
      if(ok&&nc<64) cand[nc++]=p;
    }
    if(nc==0){ occ[best]=-1; continue; }
    int p=cand[rnd(nc)];
    for(int j=0;j<7;j++){ int c=rcx[p][j]*N+rcy[p][j]; occ[c]=nPieces+1; pcell[nPieces][j]=c; }
    nPieces++;
  }
}

int main(int argc,char**argv){
  double secs = (argc>1)? atof(argv[1]) : 20.0;
  int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int shapes[8][7][2]; int ns=0;
  int cur[7][2]; memcpy(cur,base,sizeof(cur));
  for(int rot=0;rot<4;rot++){
    int t[7][2];
    for(int i=0;i<7;i++){ t[i][0]=cur[i][1]; t[i][1]=-cur[i][0]; }
    memcpy(cur,t,sizeof(cur));
    int n1[7][2],n2[7][2];
    normshape(cur,n1);
    int m[7][2]; for(int i=0;i<7;i++){m[i][0]=-cur[i][0];m[i][1]=cur[i][1];}
    normshape(m,n2);
    int f=0; for(int s=0;s<ns;s++) if(same(shapes[s],n1)) f=1;
    if(!f) memcpy(shapes[ns++],n1,sizeof(n1));
    f=0; for(int s=0;s<ns;s++) if(same(shapes[s],n2)) f=1;
    if(!f) memcpy(shapes[ns++],n2,sizeof(n2));
  }
  for(int s=0;s<ns;s++){
    int mx=0,my=0;
    for(int i=0;i<7;i++){ if(shapes[s][i][0]>mx)mx=shapes[s][i][0]; if(shapes[s][i][1]>my)my=shapes[s][i][1]; }
    for(int dx=0;dx+mx<N;dx++)for(int dy=0;dy+my<N;dy++){
      int id=nP++;
      for(int i=0;i<7;i++){ rcx[id][i]=shapes[s][i][0]+dx; rcy[id][i]=shapes[s][i][1]+dy; }
      for(int i=0;i<7;i++){ int c=rcx[id][i]*N+rcy[id][i]; if(cellCnt[c]<MAXL) cellRows[c][cellCnt[c]++]=id; }
    }
  }
  /* initial */
  initgreedy();
  bestN=nPieces; memcpy(bestP,pcell,sizeof(int)*7*nPieces);
  fprintf(stderr,"init %d\n",nPieces);
  save();
  clock_t t0=clock();
  long iters=0, acc=0;
  while(1){
    double el=((double)(clock()-t0))/CLOCKS_PER_SEC;
    if(el>secs) break;
    iters++;
    WW = 7+rnd(10); WH = 7+rnd(10);
    if(WW>WS)WW=WS; if(WH>WS)WH=WS;
    WX = rnd(N-WW+1); WY = rnd(N-WH+1);
    /* remove intersecting pieces */
    static int rem[MAXPC][7]; int nrem=0;
    int k=0;
    for(int i=0;i<nPieces;i++){
      int inside=0;
      for(int j=0;j<7;j++){ int c=pcell[i][j]; int x=c%N,y=c/N; if(x>=WX&&x<WX+WW&&y>=WY&&y<WY+WH){inside=1;break;} }
      if(inside){ memcpy(rem[nrem++],pcell[i],sizeof(int)*7); }
      else { memcpy(pcell[k++],pcell[i],sizeof(int)*7); }
    }
    nPieces=k;
    for(int i=0;i<nrem;i++) for(int j=0;j<7;j++) occ[rem[i][j]]=0;
    buildwin();
    int tries = 20 + (nrem>10? 30:0);
    int bcount=-1;
    for(int t=0;t<tries;t++){
      fillwin();
      if(lnsol>bcount){ bcount=lnsol; memcpy(ltmp,lsol,sizeof(int)*7*lnsol); lntmp=lnsol; }
    }
    int use=0;
    if(bcount>nrem) use=1;
    else if(bcount==nrem && (xr()&1)) use=1;
    if(use){
      for(int i=0;i<lntmp;i++){
        for(int j=0;j<7;j++){ occ[ltmp[i][j]]=nPieces+1; pcell[nPieces][j]=ltmp[i][j]; }
        nPieces++;
      }
      acc++;
    } else {
      for(int i=0;i<nrem;i++){
        for(int j=0;j<7;j++){ occ[rem[i][j]]=nPieces+1; pcell[nPieces][j]=rem[i][j]; }
        nPieces++;
      }
    }
    if(nPieces>bestN){
      bestN=nPieces; memcpy(bestP,pcell,sizeof(int)*7*nPieces);
      save();
      fprintf(stderr,"it=%ld best=%d t=%.1f\n",iters,bestN,el);
    }
  }
  fprintf(stderr,"done iters=%ld acc=%ld best=%d\n",iters,acc,bestN);
  return 0;
}
