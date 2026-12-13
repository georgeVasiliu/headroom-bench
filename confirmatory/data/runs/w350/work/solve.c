#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 504
#define BUF 640
static const int XD=7,YD=8,ZD=9;
static int nbr[N][6];
static int inS[N], deg[N];
static int buf[BUF], hd, tl, plen;
static int bpath[N], blen;
static unsigned long long rs=0x9E3779B97F4A7C15ULL;
static inline unsigned rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>11); }
static double nowt(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }
static inline int vid(int x,int y,int z){ return (x*YD+y)*ZD+z; }

static void build(void){
  int dx[6]={1,-1,0,0,0,0}, dy[6]={0,0,1,-1,0,0}, dz[6]={0,0,0,0,1,-1};
  for(int x=0;x<XD;x++)for(int y=0;y<YD;y++)for(int z=0;z<ZD;z++){
    int v=vid(x,y,z);
    for(int i=0;i<6;i++){
      int a=(x+dx[i]+XD)%XD,b=(y+dy[i]+YD)%YD,c=(z+dz[i]+ZD)%ZD;
      nbr[v][i]=vid(a,b,c);
    }
  }
}
static void addv(int u){
  int c=0;
  for(int k=0;k<6;k++) if(inS[nbr[u][k]]) c++;
  deg[u]=c; inS[u]=1;
  for(int k=0;k<6;k++) deg[nbr[u][k]]++;
}
static void remv(int u){
  inS[u]=0;
  for(int k=0;k<6;k++) deg[nbr[u][k]]--;
}
static void clear_state(void){ memset(inS,0,sizeof inS); memset(deg,0,sizeof deg); }

static void save_best(void){
  blen=plen;
  for(int i=0;i<plen;i++) bpath[i]=buf[(hd+i)%BUF];
}
static void load_state(const int*p,int len){
  clear_state(); hd=BUF/2; tl=BUF/2; plen=0;
  for(int i=0;i<len;i++){
    int u=p[i]; addv(u);
    if(plen==0){ buf[tl]=u; } else { tl=(tl+1)%BUF; buf[tl]=u; }
    plen++;
  }
}

static int grow(void){
  int bsc=1<<20, bu=-1, bend=0;
  for(int side=0;side<2;side++){
    int e = side==0 ? buf[tl] : buf[hd];
    for(int k=0;k<6;k++){
      int u=nbr[e][k];
      if(inS[u]||deg[u]!=1) continue;
      int s=0;
      for(int j=0;j<6;j++){ int w=nbr[u][j]; if(!inS[w]&&deg[w]==0) s++; }
      int sc = s*8 + (int)(rnd()&7);
      if(sc<bsc){ bsc=sc; bu=u; bend=side; }
    }
  }
  if(bu<0) return 0;
  addv(bu);
  if(bend==0){ tl=(tl+1)%BUF; buf[tl]=bu; } else { hd=(hd-1+BUF)%BUF; buf[hd]=bu; }
  plen++;
  return 1;
}

static void write_sol(const char*fn){
  FILE*f=fopen(fn,"w");
  if(!f) return;
  for(int i=0;i<blen;i++){
    int v=bpath[i];
    int x=v/(YD*ZD), r=v%(YD*ZD), y=r/ZD, z=r%ZD;
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
}

int main(int argc,char**argv){
  unsigned seed = argc>1? (unsigned)strtoul(argv[1],0,10):1;
  double TL = argc>2? atof(argv[2]):10.0;
  const char*outf = argc>3? argv[3] : "best.txt";
  int MAXC = argc>4? atoi(argv[4]) : 60;
  rs = seed*0x9E3779B97F4A7C15ULL + 12345;
  for(int i=0;i<30;i++) rnd();
  build();
  double t0=nowt();
  /* a few greedy restarts */
  blen=0;
  for(int t=0;t<20;t++){
    int one[1]={ (int)(rnd()%N) };
    load_state(one,1);
    while(grow());
    if(plen>blen){ save_best(); }
  }
  write_sol(outf);
  int curlen=blen;
  long iters=0;
  while(nowt()-t0<TL){
    /* perturb: cut tail by L */
    int maxc = 1 + (int)(rnd()%(unsigned)MAXC);
    int L = 1 + (int)(rnd()%(unsigned)maxc);
    if(L>=plen) L=plen-1;
    for(int i=0;i<L;i++){ int u=buf[tl]; remv(u); tl=(tl-1+BUF)%BUF; plen--; }
    while(grow());
    iters++;
    if(plen>blen){ save_best(); write_sol(outf); curlen=plen; }
    else if(plen>=curlen){ curlen=plen; }
    else if((rnd()%1000)<25){ curlen=plen; }
    else { load_state(bpath,blen); curlen=blen; }
  }
  fprintf(stderr,"seed=%u len=%d iters=%ld\n",seed,blen,iters);
  write_sol(outf);
  return 0;
}
