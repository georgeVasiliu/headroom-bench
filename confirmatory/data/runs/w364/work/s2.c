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
static int occ[NC];
static int ppc[MAXP][7];
static int npieces=0;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>11); }
static int bestpieces=0;
static int bestpc[400][7];
static const char* outfn;
static double now(){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }
static void save(){
  FILE*f=fopen(outfn,"w");
  for(int i=0;i<bestpieces;i++){
    for(int j=0;j<7;j++){ if(j)fputc(' ',f); fprintf(f,"%d %d",bestpc[i][j]%N,bestpc[i][j]/N); }
    fputc('\n',f);
  }
  fclose(f);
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
  for(int i=0;i<=NC;i++)cellstart[i]=0;
  for(int p=0;p<npl;p++)for(int j=0;j<7;j++) cellstart[plcell[p][j]+1]++;
  for(int i=0;i<NC;i++)cellstart[i+1]+=cellstart[i];
  int fill[NC]; memcpy(fill,cellstart,sizeof(int)*NC);
  for(int p=0;p<npl;p++)for(int j=0;j<7;j++){ int c2=plcell[p][j]; cellpl[fill[c2]++]=p; }
}
/* greedy dive, unlimited holes, row-major; fills occ/ppc, returns npieces */
static int dive(){
  memset(occ,0xff,sizeof(int)*NC);
  npieces=0;
  for(int idx=0;idx<NC;idx++){
    if(occ[idx]!=-1) continue;
    int cand[200]; int ncand=0;
    for(int k=cellstart[idx];k<cellstart[idx+1];k++){
      int p=cellpl[k]; int ok=1;
      for(int j=0;j<7;j++) if(occ[plcell[p][j]]!=-1){ok=0;break;}
      if(ok) cand[ncand++]=p;
    }
    if(ncand==0){ occ[idx]=-2; continue; }
    int p=cand[rnd()%ncand];
    for(int j=0;j<7;j++){ int c2=plcell[p][j]; occ[c2]=npieces; ppc[npieces][j]=c2; }
    npieces++;
  }
  return npieces;
}
/* ---- generic B&B over region [ex0..ex1]x[ey0..ey1] with hole option ---- */
static int ex0,ex1,ey0,ey1;
static int nodesleft, gplaced, gbest, grem;
static int gseq[400], gseqbest[400];
static int gfound; /* improved best in this run */
static void gdfs(int start){
  if(gplaced + grem/7 <= gbest) return;
  if(nodesleft<=0) return;
  nodesleft--;
  int c=-1;
  for(int idx=start; idx<NC; idx++){
    int x=idx%N;
    if(x<ex0){ idx += ex0-x-1; continue; }
    if(x>ex1){ idx += N-x+ex0-1; continue; }
    if(idx/N>ey1) break;
    if(occ[idx]==-1){ c=idx; break; }
  }
  if(c<0){ if(gplaced>gbest){ gbest=gplaced; memcpy(gseqbest,gseq,sizeof(int)*gplaced); gfound=1; } return; }
  int n=cellstart[c+1]-cellstart[c]; int base=cellstart[c];
  int off = (n>1)? (int)(rnd()%n) : 0;
  for(int t=0;t<n;t++){
    int p=cellpl[base+((t+off)%n)];
    int ok=1;
    for(int j=0;j<7;j++){ int cc=plcell[p][j]; int x=cc%N,y=cc/N;
      if(x<ex0||x>ex1||y<ey0||y>ey1){ok=0;break;}
      if(occ[cc]!=-1){ok=0;break;} }
    if(!ok)continue;
    for(int j=0;j<7;j++) occ[plcell[p][j]]=-3;
    gseq[gplaced++]=p; grem-=7;
    gdfs(c+1);
    gplaced--; grem+=7;
    for(int j=0;j<7;j++) occ[plcell[p][j]]=-1;
    if(nodesleft<=0) return;
  }
  { int sv=occ[c]; occ[c]=-2; grem--; gdfs(c+1); grem++; occ[c]=sv; }
}
int main(int argc,char**argv){
  build();
  double t0=now();
  double T = argc>1? atof(argv[1]) : 10.0;
  outfn = argc>2? argv[2] : "/work/best.txt";
  rs ^= (unsigned long long)time(NULL)*2654435761u + (unsigned long long)clock();
  int seed = argc>3? atoi(argv[3]) : 0;
  rs += seed*0x9E3779B97F4A7C15ULL;
  /* phase 1: many greedy dives */
  double t1=now()+T*0.10;
  long nd=0;
  while(now()<t1){
    int v=dive(); nd++;
    if(v>bestpieces){ bestpieces=v; memcpy(bestpc,ppc,sizeof(int)*7*v); save(); }
  }
  fprintf(stderr,"dives=%ld best=%d\n",nd,bestpieces);
  /* phase 2: B&B global with node caps, seeded */
  double t2=now()+T*0.45;
  long nb=0;
  while(now()<t2 && bestpieces<315){
    /* start from empty board */
    memset(occ,0xff,sizeof(int)*NC);
    ex0=0;ex1=N-1;ey0=0;ey1=N-1;
    gplaced=0; grem=NC; gbest=bestpieces; gfound=0;
    nodesleft = 200000;
    gdfs(0);
    nb++;
    if(gfound){ bestpieces=gbest; for(int i=0;i<gbest;i++){int p=gseqbest[i]; for(int j=0;j<7;j++) bestpc[i][j]=plcell[p][j];} save(); }
  }
  fprintf(stderr,"bnb runs=%ld best=%d\n",nb,bestpieces);
  printf("%d\n",bestpieces);
  return 0;
}
