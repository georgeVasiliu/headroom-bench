#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define MAXP 400

static int P0[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static int nsh=0;
static int shp[8][7][2];

static void normalize(int c[7][2], int out[7][2]){
  int mx=99,my=99;
  for(int i=0;i<7;i++){if(c[i][0]<mx)mx=c[i][0];if(c[i][1]<my)my=c[i][1];}
  for(int i=0;i<7;i++){out[i][0]=c[i][0]-mx;out[i][1]=c[i][1]-my;}
  for(int i=0;i<7;i++)for(int j=i+1;j<7;j++) if(out[j][0]<out[i][0]||(out[j][0]==out[i][0]&&out[j][1]<out[i][1])){int t=out[i][0];out[i][0]=out[j][0];out[j][0]=t;t=out[i][1];out[i][1]=out[j][1];out[j][1]=t;}
}
static int eqs(int a[7][2],int b[7][2]){for(int i=0;i<7;i++)if(a[i][0]!=b[i][0]||a[i][1]!=b[i][1])return 0;return 1;}

static int npl=0;
static int plcell[18000][7];
static int cellstart[NC+1];
static int cellpl[140000];

static int occ[NC];              /* -1 free, >=0 piece id, -3 temp occupied */
static int ppc[MAXP][7];
static int npieces=0;

static unsigned long long rs=88172645463325252ULL;
static inline unsigned rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>11); }

static int bestpieces=0;
static int bestpc[400][7];
static double tlimit;

static double now(){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

static void save(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<bestpieces;i++){
    for(int j=0;j<7;j++){ if(j)fputc(' ',f); fprintf(f,"%d %d",bestpc[i][j]%N,bestpc[i][j]/N); }
    fputc('\n',f);
  }
  fclose(f);
}
static void checkbest(const char*fn){
  if(npieces>bestpieces){ bestpieces=npieces; memcpy(bestpc,ppc,sizeof(int)*7*npieces); save(fn); }
}

static void build(){
  int c[7][2];
  for(int i=0;i<7;i++){c[i][0]=P0[i][0];c[i][1]=P0[i][1];}
  for(int r=0;r<4;r++){
    if(r){int nc2[7][2];for(int i=0;i<7;i++){nc2[i][0]=c[i][1];nc2[i][1]=-c[i][0];}for(int i=0;i<7;i++){c[i][0]=nc2[i][0];c[i][1]=nc2[i][1];}}
    int out[7][2];
    normalize(c,out); int dup=0; for(int s=0;s<nsh;s++) if(eqs(shp[s],out))dup=1;
    if(!dup){memcpy(shp[nsh],out,sizeof out);nsh++;}
    int m[7][2]; for(int i=0;i<7;i++){m[i][0]=-c[i][0];m[i][1]=c[i][1];}
    normalize(m,out); dup=0; for(int s=0;s<nsh;s++) if(eqs(shp[s],out))dup=1;
    if(!dup){memcpy(shp[nsh],out,sizeof out);nsh++;}
  }
  npl=0;
  for(int s=0;s<nsh;s++)for(int dx=0;dx<N;dx++)for(int dy=0;dy<N;dy++){
    int ok=1;
    for(int i=0;i<7;i++){int x=shp[s][i][0]+dx,y=shp[s][i][1]+dy; if(x<0||x>=N||y<0||y>=N){ok=0;break;}}
    if(!ok)continue;
    for(int i=0;i<7;i++){int x=shp[s][i][0]+dx,y=shp[s][i][1]+dy; plcell[npl][i]=y*N+x;}
    npl++;
  }
  for(int i=0;i<NC;i++)cellstart[i]=0;
  for(int p=0;p<npl;p++)for(int j=0;j<7;j++) cellstart[plcell[p][j]+1]++;
  for(int i=0;i<NC;i++)cellstart[i+1]+=cellstart[i];
  int fill[NC]; memcpy(fill,cellstart,sizeof(int)*NC);
  for(int p=0;p<npl;p++)for(int j=0;j<7;j++){ int c2=plcell[p][j]; cellpl[fill[c2]++]=p; }
}

/* randomized greedy dive with hole budget H; returns 1 on success */
static int dive(int H){
  memset(occ,0xff,sizeof(int)*NC);
  npieces=0; int holes=0;
  for(int idx=0;idx<NC;idx++){
    if(occ[idx]!=-1) continue;
    int cand[200]; int ncand=0;
    for(int k=cellstart[idx];k<cellstart[idx+1];k++){
      int p=cellpl[k]; int ok=1;
      for(int j=0;j<7;j++) if(occ[plcell[p][j]]!=-1){ok=0;break;}
      if(ok) cand[ncand++]=p;
    }
    if(ncand==0){ if(holes<H){ occ[idx]=-2; holes++; continue;} return 0; }
    int p=cand[rnd()%ncand];
    for(int j=0;j<7;j++){ int c2=plcell[p][j]; occ[c2]=npieces; ppc[npieces][j]=c2; }
    npieces++;
  }
  return 1;
}

/* ---------- LNS window solve ---------- */
static int ex0,ex1,ey0,ey1;
static int nodesleft, wplaced, wbest, wrem;
static int wseq[400], wseqbest[400];

static void wdfs(int start){
  if(wplaced + wrem/7 <= wbest) return;
  if(nodesleft<=0) return;
  nodesleft--;
  int c=-1;
  for(int idx=start; idx<NC; idx++){
    int x=idx%N;
    if(x<ex0){ idx += ex0-x-1; continue; }
    if(x>ex1){ idx += N-x+ex0-1; continue; }
    int y=idx/N; if(y>ey1) break;
    if(occ[idx]==-1){ c=idx; break; }
  }
  if(c<0){ if(wplaced>wbest){ wbest=wplaced; memcpy(wseqbest,wseq,sizeof(int)*wplaced);} return; }
  /* placements covering c first */
  int n=cellstart[c+1]-cellstart[c];
  int base=cellstart[c];
  int off = (n>1)? (int)(rnd()%n) : 0;
  for(int t=0;t<n;t++){
    int p=cellpl[base+((t+off)%n)];
    int ok=1;
    for(int j=0;j<7;j++){ int cc=plcell[p][j]; int x=cc%N,y=cc/N;
      if(x<ex0||x>ex1||y<ey0||y>ey1){ok=0;break;}
      if(occ[cc]!=-1){ok=0;break;} }
    if(!ok)continue;
    for(int j=0;j<7;j++) occ[plcell[p][j]]=-3;
    wseq[wplaced++]=p; wrem-=7;
    wdfs(c+1);
    wplaced--; wrem+=7;
    for(int j=0;j<7;j++) occ[plcell[p][j]]=-1;
    if(nodesleft<=0) return;
  }
  /* hole option */
  wrem--; 
  { int saveocc=occ[c]; occ[c]=-2; wdfs(c+1); occ[c]=saveocc; }
  wrem++;
}

static int remp[200][7]; static int nrem;

static void lns_iter(int L, int cap, int* holeseed){
  int cx,cy;
  int nholes=0; int holecells[NC];
  for(int i=0;i<NC;i++) if(occ[i]==-1) holecells[nholes++]=i;
  unsigned r=rnd();
  if((r%3)!=0 && nholes>0){ int h=holecells[rnd()%nholes]; cx=h%N; cy=h/N; }
  else { cx=rnd()%N; cy=rnd()%N; }
  int hx=L/2, hy=L/2;
  int wx0=cx-hx, wx1=cx-hx+L-1, wy0=cy-hy, wy1=cy-hy+L-1;
  if(wx0<0){wx1-=wx0;wx0=0;} if(wy0<0){wy1-=wy0;wy0=0;}
  if(wx1>N-1){wx0-=wx1-(N-1);wx1=N-1;} if(wy1>N-1){wy0-=wy1-(N-1);wy1=N-1;}
  if(wx0<0)wx0=0; if(wy0<0)wy0=0;
  ex0=wx0-3; if(ex0<0)ex0=0; ex1=wx1+3; if(ex1>N-1)ex1=N-1;
  ey0=wy0-3; if(ey0<0)ey0=0; ey1=wy1+3; if(ey1>N-1)ey1=N-1;
  /* remove pieces intersecting W */
  nrem=0;
  for(int i=0;i<npieces;i++){
    int hit=0;
    for(int j=0;j<7;j++){ int cc=ppc[i][j]; int x=cc%N,y=cc/N;
      if(x>=wx0&&x<=wx1&&y>=wy0&&y<=wy1){hit=1;break;} }
    if(hit){ memcpy(remp[nrem++],ppc[i],sizeof(int)*7); for(int j=0;j<7;j++) occ[ppc[i][j]]=-1; }
    else { memcpy(ppc[i],ppc[i],0); }
  }
  /* compact */
  if(nrem){
    int w=0;
    for(int i=0;i<npieces;i++){
      int hit=0;
      /* determine if piece i still present: check its first cell occ */
      if(occ[ppc[i][0]]==i){ /* still ours? */ }
      (void)hit;
    }
  }
  /* simpler: rebuild piece list from occ */
  int w=0;
  int seen[400]; memset(seen,0,sizeof(int)*400);
  /* occ stores piece id; but ids are stale after removal. Instead: pieces that remain are those whose first cell occ == their id */
  for(int i=0;i<npieces;i++){
    int keep=1;
    for(int j=0;j<7;j++) if(occ[ppc[i][j]]!=i){keep=0;break;}
    if(keep){ memcpy(ppc[w],ppc[i],sizeof(int)*7); if(w!=i){ for(int j=0;j<7;j++) occ[ppc[w][j]]=w; } w++; }
  }
  npieces=w;
  (void)seen;
  /* free cells in E */
  wrem=0;
  for(int y=ey0;y<=ey1;y++)for(int x=ex0;x<=ex1;x++) if(occ[y*N+x]==-1) wrem++;
  wbest=0; wplaced=0; nodesleft=cap;
  wdfs(ey0*N+ex0);
  if(wbest>=nrem){
    for(int i=0;i<wbest;i++){ int p=wseqbest[i];
      for(int j=0;j<7;j++){ int cc=plcell[p][j]; occ[cc]=npieces; ppc[npieces][j]=cc; }
      npieces++;
    }
  } else {
    for(int i=0;i<nrem;i++){ for(int j=0;j<7;j++){ int cc=remp[i][j]; occ[cc]=npieces; ppc[npieces][j]=cc; } npieces++; }
  }
  (void)holeseed;
}

int main(int argc,char**argv){
  build();
  double t0=now();
  tlimit = argc>1? atof(argv[1]) : 10.0;
  const char* outfn = argc>2? argv[2] : "/work/best.txt";
  rs ^= (unsigned long long)time(NULL)*2654435761u;
  /* phase 1: dives with H=4 */
  long tries=0;
  while(now()-t0 < tlimit*0.15){
    if(dive(4)){ checkbest(outfn); tries++; if(bestpieces>=315) break; }
    tries++;
  }
  fprintf(stderr,"H4 dives=%ld best=%d t=%.2f\n",tries,bestpieces,now()-t0);
  /* phase 2: dives with larger H to get a base packing */
  if(bestpieces<315){
    for(int H=11;H<=60 && bestpieces<314;H+=7){
      long t2=0; double ts=now();
      while(now()-ts<0.3){ if(dive(H)) checkbest(outfn); t2++; }
      fprintf(stderr,"H%d dives=%ld best=%d\n",H,t2,bestpieces);
    }
  }
  if(bestpieces==0){ /* ensure something */ }
  /* load best into current state */
  memset(occ,0xff,sizeof(int)*NC);
  npieces=bestpieces;
  for(int i=0;i<bestpieces;i++) for(int j=0;j<7;j++){ occ[bestpc[i][j]]=i; ppc[i][j]=bestpc[i][j]; }
  /* phase 3: LNS */
  long it=0;
  while(now()-t0 < tlimit){
    int L = 6 + (int)(rnd()%6);
    int cap = 3000 + (int)(rnd()%8000);
    lns_iter(L,cap,0);
    it++;
    checkbest(outfn);
    if(bestpieces>=315) break;
  }
  fprintf(stderr,"LNS iters=%ld best=%d\n",it,bestpieces);
  printf("%d\n",bestpieces);
  return 0;
}
