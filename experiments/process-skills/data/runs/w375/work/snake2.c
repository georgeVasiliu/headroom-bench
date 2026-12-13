#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAXN 512
static int A,B,C,N;
static int nbr[MAXN][6];
static int cnt[MAXN];
static int inpath[MAXN];
static int path[MAXN], pathlen;
static int bestpath[MAXN], bestlen;
static int savepath[MAXN];
static int dfsbest[MAXN], dfsbestlen;
static int dfscount, dfsbudget;
static int seedmode;
static unsigned long long rs;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int n){ return (int)(xr()%(unsigned)n); }

static int idx(int x,int y,int z){ return (x*B+y)*C+z; }

static void build(void){
  N=A*B*C;
  for(int x=0;x<A;x++)for(int y=0;y<B;y++)for(int z=0;z<C;z++){
    int v=idx(x,y,z),d=0;
    if(A>1){ nbr[v][d++]=idx((x+1)%A,y,z); nbr[v][d++]=idx((x+A-1)%A,y,z); }
    if(B>1){ nbr[v][d++]=idx(x,(y+1)%B,z); nbr[v][d++]=idx(x,(y+B-1)%B,z); }
    if(C>1){ nbr[v][d++]=idx(x,y,(z+1)%C); nbr[v][d++]=idx(x,y,(z+C-1)%C); }
    for(;d<6;d++) nbr[v][d]=-1;
  }
}
static inline void addv(int v){ inpath[v]=1; path[pathlen++]=v; for(int i=0;i<6;i++){int u=nbr[v][i]; if(u>=0) cnt[u]++;} }
static inline void remv(void){ int v=path[--pathlen]; inpath[v]=0; for(int i=0;i<6;i++){int u=nbr[v][i]; if(u>=0) cnt[u]--;} }
static void reset(void){ pathlen=0; memset(inpath,0,sizeof inpath); memset(cnt,0,sizeof cnt); }

static inline int cands(int e,int *c){
  int nc=0;
  for(int i=0;i<6;i++){ int u=nbr[e][i]; if(u>=0 && !inpath[u] && cnt[u]==1) c[nc++]=u; }
  return nc;
}
static void grow(void){
  int c[6];
  for(;;){
    int nc=cands(path[pathlen-1],c);
    if(!nc) return;
    addv(c[nc==1?0:rnd(nc)]);
  }
}
static void reverse_path(void){
  for(int i=0,j=pathlen-1;i<j;i++,j--){ int t=path[i]; path[i]=path[j]; path[j]=t; }
}

static void dfs(void){
  if(pathlen>dfsbestlen){ dfsbestlen=pathlen; memcpy(dfsbest,path,sizeof(int)*pathlen); }
  if(++dfscount>=dfsbudget) return;
  int c[6];
  int nc=cands(path[pathlen-1],c);
  for(int i=nc-1;i>0;i--){ int j=rnd(i+1); int t=c[i];c[i]=c[j];c[j]=t; }
  for(int i=0;i<nc;i++){
    addv(c[i]); dfs(); remv();
    if(dfscount>=dfsbudget) return;
  }
}

static double tlimit;
static inline double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

int main(int argc,char**argv){
  A=atoi(argv[1]); B=atoi(argv[2]); C=atoi(argv[3]);
  rs = argc>4? strtoull(argv[4],0,10)*2654435761ULL+12345 : 88172645463325252ULL;
  if(!rs) rs=12345;
  tlimit = argc>5? atof(argv[5]) : 10.0;
  int Lmax = argc>6? atoi(argv[6]) : 30;
  dfsbudget = argc>7? atoi(argv[7]) : 20000;
  build();
  double t0=now();
  bestlen=0;
  long long iters=0;

  reset(); addv(rnd(N)); grow();
  memcpy(bestpath,path,sizeof(int)*pathlen); bestlen=pathlen;

  while(now()-t0 < tlimit){
    iters++;
    if(rnd(5000)==0){
      reset(); addv(rnd(N)); grow();
      if(pathlen>bestlen){ bestlen=pathlen; memcpy(bestpath,path,sizeof(int)*pathlen); }
      continue;
    }
    memcpy(savepath,path,sizeof(int)*pathlen);
    int curlen=pathlen;
    if(rnd(2)) reverse_path();
    int L = 1 + rnd(Lmax);
    int trunc = curlen-L; if(trunc<1) trunc=1;
    while(pathlen>trunc) remv();
    dfscount=0; dfsbestlen=pathlen; memcpy(dfsbest,path,sizeof(int)*pathlen);
    dfs();
    if(dfsbestlen>=curlen){
      reset(); for(int i=0;i<dfsbestlen;i++) addv(dfsbest[i]);
      if(pathlen>bestlen){ bestlen=pathlen; memcpy(bestpath,path,sizeof(int)*pathlen); }
    } else {
      reset(); for(int i=0;i<curlen;i++) addv(savepath[i]);
    }
  }
  printf("%dx%dx%d best %d iters %lld\n",A,B,C,bestlen,iters);
  char fn[64]; sprintf(fn,"/work/out_%d_%d_%d.txt",A,B,C);
  FILE*f=fopen(fn,"w");
  for(int i=0;i<bestlen;i++){
    int v=bestpath[i]; int z=v%C; int y=(v/C)%B; int x=v/(B*C);
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
  return 0;
}
