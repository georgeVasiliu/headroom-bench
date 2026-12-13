#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define CELLS 2209
#define MAXP 30000
#define MAXL 90
#define MAXPC 400
#define RCELLS (MAXPC*7)
#define MAXLP 20000

static int rcx[MAXP][7], rcy[MAXP][7];
static int cellCnt[CELLS];
static int cellRows[CELLS][MAXL];
static int nP=0;

static int occ[CELLS];
static int pcell[MAXPC][7];
static int nPieces=0;
static int bestN=0;
static int bestP[MAXPC][7];

static unsigned long long rngs=88172645463325252ULL;
static unsigned long long xr(void){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return rngs; }
static int rnd(int n){ return (int)(xr()%(unsigned)n); }

static int freeMask[CELLS];
static int lidx[CELLS];
static int fcell[RCELLS];
static int nfc;
static int covc[RCELLS], avail[RCELLS], alive[RCELLS];
static int lpc[MAXLP][7];
static int lpl[RCELLS][MAXL];
static int lplCnt[RCELLS];
static int nLP;
static int stamp[MAXLP];
static int stampv=0;
static int lsol[120][7]; static int lnsol;
static int bsol[120][7]; static int bnsol;

static void buildfree(void){
  for(int i=0;i<nfc;i++) lplCnt[i]=0;
  nLP=0;
  for(int p=0;p<nP;p++){
    int ok=1;
    for(int j=0;j<7;j++){ if(!freeMask[rcx[p][j]*N+rcy[p][j]]){ok=0;break;} }
    if(!ok) continue;
    if(nLP>=MAXLP) break;
    for(int j=0;j<7;j++) lpc[nLP][j]=lidx[rcx[p][j]*N+rcy[p][j]];
    for(int j=0;j<7;j++){ int c=lpc[nLP][j]; if(lplCnt[c]<MAXL) lpl[c][lplCnt[c]++]=nLP; }
    nLP++;
  }
}

static void fillfree(void){
  for(int i=0;i<nfc;i++){ covc[i]=0; alive[i]=1; avail[i]=lplCnt[i]; }
  lnsol=0;
  for(;;){
    int best=-1,bestk=1000000,ties=0;
    for(int i=0;i<nfc;i++){
      if(!alive[i]||covc[i]) continue;
      int k=avail[i];
      if(k<bestk){bestk=k;best=i;ties=1;}
      else if(k==bestk){ties++; if(rnd(ties)==0) best=i;}
    }
    if(best<0) break;
    if(bestk<=0){
      alive[best]=0;
      stampv++;
      for(int t=0;t<lplCnt[best];t++){ int q=lpl[best][t]; if(stamp[q]==stampv) continue; stamp[q]=stampv; for(int j=0;j<7;j++) avail[lpc[q][j]]--; }
      continue;
    }
    int cand[64],nc=0;
    for(int t=0;t<lplCnt[best];t++){
      int p=lpl[best][t]; int ok=1;
      for(int j=0;j<7;j++){ if(covc[lpc[p][j]]){ok=0;break;} }
      if(ok&&nc<64) cand[nc++]=p;
    }
    if(nc==0){ alive[best]=0; continue; }
    int p=cand[rnd(nc)];
    stampv++;
    for(int j=0;j<7;j++){
      int u=lpc[p][j]; covc[u]=1;
      for(int t=0;t<lplCnt[u];t++){ int q=lpl[u][t]; if(stamp[q]==stampv) continue; stamp[q]=stampv; for(int z=0;z<7;z++) avail[lpc[q][z]]--; }
    }
    if(lnsol<120){
      for(int j=0;j<7;j++) lsol[lnsol][j]=fcell[lpc[p][j]];
      lnsol++;
    }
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
    if(bestk==0){ occ[best]=-1; continue; }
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
  if(argc>2) rngs = 88172645463325252ULL ^ ((unsigned long long)atoi(argv[2])*2654435761ULL+12345ULL);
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
  initgreedy();
  bestN=nPieces; memcpy(bestP,pcell,sizeof(int)*7*nPieces);
  fprintf(stderr,"init %d\n",nPieces);
  save();
  clock_t t0=clock();
  long iters=0, acc=0, impr=0;
  static int rem[MAXPC][7];
  while(1){
    double el=((double)(clock()-t0))/CLOCKS_PER_SEC;
    if(el>secs) break;
    iters++;
    int ww=6+rnd(10), wh=6+rnd(10);
    int wx=rnd(N-ww+1), wy=rnd(N-wh+1);
    int nrem=0,k=0;
    for(int i=0;i<nPieces;i++){
      int inside=0;
      for(int j=0;j<7;j++){ int c=pcell[i][j]; int x=c%N,y=c/N; if(x>=wx&&x<wx+ww&&y>=wy&&y<wy+wh){inside=1;break;} }
      if(inside) memcpy(rem[nrem++],pcell[i],sizeof(int)*7);
      else memcpy(pcell[k++],pcell[i],sizeof(int)*7);
    }
    nPieces=k;
    for(int i=0;i<nrem;i++) for(int j=0;j<7;j++){ int c=rem[i][j]; occ[c]=0; freeMask[c]=1; }
    nfc=0;
    for(int i=0;i<nrem;i++) for(int j=0;j<7;j++){ int c=rem[i][j]; if(lidx[c]!=-(i*7+j+1)){ } }
    /* build lidx / fcell for the free cells (dedupe) */
    nfc=0;
    for(int i=0;i<nrem;i++) for(int j=0;j<7;j++){
      int c=rem[i][j];
      if(freeMask[c]==1){ freeMask[c]=2; lidx[c]=nfc; fcell[nfc++]=c; }
    }
    for(int i=0;i<nfc;i++) freeMask[fcell[i]]=1;
    buildfree();
    if(iters<12) fprintf(stderr,"it=%ld nrem=%d nfc=%d nLP=%d\n",iters,nrem,nfc,nLP);
    int tries = 8;
    bnsol=-1;
    for(int t=0;t<tries;t++){
      fillfree();
      if(lnsol>bnsol){ bnsol=lnsol; memcpy(bsol,lsol,sizeof(int)*7*lnsol); }
    }
    int use=0;
    if(bnsol>nrem) use=1;
    else if(bnsol==nrem && (xr()&3)==0) use=1;
    if(use){
      for(int i=0;i<bnsol;i++){
        for(int j=0;j<7;j++){ occ[bsol[i][j]]=nPieces+1; pcell[nPieces][j]=bsol[i][j]; }
        nPieces++;
      }
      acc++;
    } else {
      for(int i=0;i<nrem;i++){
        for(int j=0;j<7;j++){ occ[rem[i][j]]=nPieces+1; pcell[nPieces][j]=rem[i][j]; }
        nPieces++;
      }
    }
    for(int i=0;i<nfc;i++) freeMask[fcell[i]]=0;
    if(nPieces>bestN){
      bestN=nPieces; memcpy(bestP,pcell,sizeof(int)*7*nPieces);
      save(); impr++;
      fprintf(stderr,"it=%ld best=%d t=%.1f\n",iters,bestN,el);
    }
  }
  fprintf(stderr,"done iters=%ld acc=%ld impr=%ld best=%d\n",iters,acc,impr,bestN);
  return 0;
}
