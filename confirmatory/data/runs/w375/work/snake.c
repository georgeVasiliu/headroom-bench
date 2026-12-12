#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 504
static int nbr[N][6];
static int cnt[N];
static int inpath[N];
static int path[N], pathlen;
static int bestpath[N], bestlen;
static int savepath[N];

static unsigned long long rs;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int n){ return (int)(xr()%(unsigned)n); }

static void build(void){
  int x,y,z,d;
  for(x=0;x<7;x++)for(y=0;y<8;y++)for(z=0;z<9;z++){
    int v=(x*8+y)*9+z; d=0;
    nbr[v][d++]=(((x+1)%7)*8+y)*9+z;
    nbr[v][d++]=(((x+6)%7)*8+y)*9+z;
    nbr[v][d++]=(x*8+(y+1)%8)*9+z;
    nbr[v][d++]=(x*8+(y+7)%8)*9+z;
    nbr[v][d++]=(x*8+y)*9+(z+1)%9;
    nbr[v][d++]=(x*8+y)*9+(z+8)%9;
  }
}

static inline void addv(int v){ inpath[v]=1; path[pathlen++]=v; for(int i=0;i<6;i++) cnt[nbr[v][i]]++; }
static inline void remv(void){ int v=path[--pathlen]; inpath[v]=0; for(int i=0;i<6;i++) cnt[nbr[v][i]]--; }

static void reset(void){ pathlen=0; memset(inpath,0,sizeof inpath); memset(cnt,0,sizeof cnt); }

/* candidates to append at end e (e = path[pathlen-1]) */
static inline int cands(int e,int *c){
  int nc=0; int *nb=nbr[e];
  for(int i=0;i<6;i++){ int u=nb[i]; if(!inpath[u] && cnt[u]==1) c[nc++]=u; }
  return nc;
}

/* lookahead score: number of continuations after adding u */
static inline int look(int u){
  addv(u);
  int c[6]; int nc=cands(u,c);
  remv();
  return nc;
}

static int mode; /* heuristic variant */
static double tlimit;
static inline double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

/* grow greedily/randomly from tail until stuck */
static void grow(int lookahead){
  int c[6];
  for(;;){
    int nc=cands(path[pathlen-1],c);
    if(nc==0) return;
    int pick;
    if(nc==1) pick=c[0];
    else if(lookahead){
      int bests=-1, bi=0;
      for(int i=0;i<nc;i++){ int s=look(c[i]); if(s>bests){bests=s;bi=i;} }
      pick=c[bi];
    } else pick=c[rnd(nc)];
    addv(pick);
  }
}

/* try to grow at the front end (path[0]) by reversing */
static void reverse_path(void){
  for(int i=0,j=pathlen-1;i<j;i++,j--){ int t=path[i]; path[i]=path[j]; path[j]=t; }
}

int main(int argc,char**argv){
  rs = argc>1? strtoull(argv[1],0,10)*2654435761ULL+12345 : 88172645463325252ULL;
  if(!rs) rs=12345;
  tlimit = argc>2? atof(argv[2]) : 10.0;
  mode = argc>3? atoi(argv[3]) : 0;
  int Lmax = argc>4? atoi(argv[4]) : 20;
  build();
  double t0=now();
  bestlen=0;
  long long iters=0, restarts=0;

  /* initial: random greedy */
  reset();
  addv(rnd(N));
  grow(mode&1);
  memcpy(bestpath,path,sizeof(int)*pathlen); bestlen=pathlen;

  while(now()-t0 < tlimit){
    iters++;
    /* with small probability, full restart */
    if(rnd(2000)==0){
      restarts++;
      reset();
      addv(rnd(N));
      grow(mode&1);
      if(pathlen>bestlen){ bestlen=pathlen; memcpy(bestpath,path,sizeof(int)*pathlen); }
      continue;
    }
    /* save current */
    memcpy(savepath,path,sizeof(int)*pathlen);
    int curlen=pathlen;
    /* maybe reverse so truncation acts at other end */
    if(rnd(2)) reverse_path();
    /* truncate random amount */
    int L = 1 + rnd(Lmax);
    int trunc = curlen - L;
    if(trunc<1) trunc=1;
    while(pathlen>trunc) remv();
    grow(mode&1);
    /* maybe also try front growth */
    if(pathlen>=curlen){
      /* accept */
      if(pathlen>bestlen){ bestlen=pathlen; memcpy(bestpath,path,sizeof(int)*pathlen); }
    } else {
      /* revert */
      reset();
      for(int i=0;i<curlen;i++) addv(savepath[i]);
    }
  }
  printf("best %d iters %lld restarts %lld\n",bestlen,iters,restarts);
  /* write solution */
  FILE*f=fopen("/work/out.txt","w");
  for(int i=0;i<bestlen;i++){
    int v=bestpath[i]; int z=v%9; int y=(v/9)%8; int x=v/72;
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
  return 0;
}
