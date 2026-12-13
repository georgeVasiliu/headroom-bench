#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define NMAX 600
static int DIM[3], nv;
static int nbr[NMAX][6], nnb[NMAX];
static int inS[NMAX], deg[NMAX];
static int stamp[NMAX], queue[NMAX];
static int curstamp=0;
static int slen=0;
static int bestLen=0, bestPath[NMAX];
static double LAM=1.0, MU=1.2, NU=1.0;
static unsigned long long rs=0x243F6A8885A308D3ULL;
static inline unsigned rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>11); }
static inline double rnd01(void){ return (rnd()&0xFFFFFF)/16777216.0; }
static double nowt(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

static void build(void){
  nv=DIM[0]*DIM[1]*DIM[2];
  for(int x=0;x<DIM[0];x++)for(int y=0;y<DIM[1];y++)for(int z=0;z<DIM[2];z++){
    int v=(x*DIM[1]+y)*DIM[2]+z;
    int c[3]={x,y,z}; int nn=0;
    for(int d=0;d<3;d++){
      if(DIM[d]<3) continue;
      for(int s=1;s>=-1;s-=2){
        int w[3]={c[0],c[1],c[2]}; w[d]=(w[d]+s+DIM[d])%DIM[d];
        int u=(w[0]*DIM[1]+w[1])*DIM[2]+w[2];
        nbr[v][nn++]=u;
      }
    }
    nnb[v]=nn;
  }
}

static double cost_of(int*pc,int*pcy,int*pdv){
  curstamp++;
  int comps=0,cyc=0,dv=0;
  for(int i=0;i<nv;i++){
    if(!inS[i]) continue;
    if(deg[i]>2) dv+=deg[i]-2;
    if(stamp[i]==curstamp) continue;
    int qh=0,qt=0; queue[qt++]=i; stamp[i]=curstamp; int cnt=1, all2=1;
    while(qh<qt){
      int v=queue[qh++];
      if(deg[v]!=2) all2=0;
      for(int k=0;k<nnb[v];k++){ int w=nbr[v][k]; if(inS[w]&&stamp[w]!=curstamp){ stamp[w]=curstamp; queue[qt++]=w; cnt++; } }
    }
    comps++;
    if(all2&&cnt>=3) cyc++;
  }
  if(pc)*pc=comps; if(pcy)*pcy=cyc; if(pdv)*pdv=dv;
  return -(double)slen + LAM*(comps-1) + MU*cyc + NU*dv;
}

static void addv(int u){ inS[u]=1; for(int k=0;k<nnb[u];k++) deg[nbr[u][k]]++; slen++; }
static void remv(int u){ inS[u]=0; for(int k=0;k<nnb[u];k++) deg[nbr[u][k]]--; slen--; }

/* extract path order from current S (assumes single path) */
static int extract(int*out){
  if(slen==0) return 0;
  int start=-1;
  for(int i=0;i<nv;i++) if(inS[i]&&deg[i]<=1){ start=i; break; }
  if(start<0) return 0;
  int len=0, prev=-1, cur=start;
  while(1){
    out[len++]=cur;
    int nx=-1;
    for(int k=0;k<nnb[cur];k++){ int w=nbr[cur][k]; if(inS[w]&&w!=prev){ nx=w; break; } }
    if(nx<0) break;
    prev=cur; cur=nx;
    if(cur==start) break;
    if(len>nv) return 0;
  }
  return len;
}

static void write_sol(const char*fn,const int*p,int len){
  FILE*f=fopen(fn,"w"); if(!f) return;
  for(int i=0;i<len;i++){
    int v=p[i];
    int x=v/(DIM[1]*DIM[2]), r=v%(DIM[1]*DIM[2]), y=r/DIM[2], z=r%DIM[2];
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
}

int main(int argc,char**argv){
  unsigned seed = argc>1?(unsigned)strtoul(argv[1],0,10):1;
  double TL = argc>2?atof(argv[2]):10.0;
  const char*outf = argc>3?argv[3]:"best.txt";
  DIM[0]=argc>4?atoi(argv[4]):7;
  DIM[1]=argc>5?atoi(argv[5]):8;
  DIM[2]=argc>6?atoi(argv[6]):9;
  rs = seed*0x9E3779B97F4A7C15ULL + 99991;
  for(int i=0;i<50;i++) rnd();
  build();
  memset(inS,0,sizeof inS); memset(deg,0,sizeof deg);
  double t0=nowt();
  double T=0.9, Tmin=0.06;
  double cur = cost_of(0,0,0);
  long iters=0;
  int sinceBest=0, maxs=0, maxc=0;
  double tstart=t0;
  while(nowt()-t0<TL){
    /* annealing temperature as function of time */
    double frac=(nowt()-t0)/TL;
    T = 0.9*exp(log(Tmin/0.9)*frac);
    for(int inner=0; inner<2000; inner++){
      int v=(int)(rnd()%nv);
      if(inS[v]) remv(v); else addv(v);
      int c,cy,dv;
      double nc=cost_of(&c,&cy,&dv);
      double d=nc-cur;
      if(d<=0 || rnd01()<exp(-d/T)){ cur=nc; }
      else { if(inS[v]) remv(v); else addv(v); }
      iters++; if(slen>maxs){maxs=slen;maxc=c;}
      if(c==1&&cy==0&&dv==0&&slen>bestLen){
        bestLen=slen;
        extract(bestPath);
        write_sol(outf,bestPath,bestLen);
      }
    }
  }
  fprintf(stderr,"seed=%u best=%d iters=%ld maxs=%d maxc=%d\n",seed,bestLen,iters,maxs,maxc);
  write_sol(outf,bestPath,bestLen);
  return 0;
}
