#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define N 504
#define D0 7
#define D1 8
#define D2 9

static int nb[N][6];
static int pos[N], adj[N], path[N], m;
static int curlen = 0, curpath[N];
static int bestlen=0,bestpath[N];
static int tol=2;
static uint64_t rs = 88172645463325252ULL;
static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd()%(uint64_t)n); }

static inline int vid(int x,int y,int z){ return (x*D1+y)*D2+z; }

static void init(void){
  for(int x=0;x<D0;x++)for(int y=0;y<D1;y++)for(int z=0;z<D2;z++){
    int v=vid(x,y,z), k=0;
    nb[v][k++]=vid((x+1)%D0,y,z);
    nb[v][k++]=vid((x+D0-1)%D0,y,z);
    nb[v][k++]=vid(x,(y+1)%D1,z);
    nb[v][k++]=vid(x,(y+D1-1)%D1,z);
    nb[v][k++]=vid(x,y,(z+1)%D2);
    nb[v][k++]=vid(x,y,(z+D2-1)%D2);
  }
}
static inline void addv(int v){ pos[v]=m; path[m++]=v; for(int i=0;i<6;i++) adj[nb[v][i]]++; }
static inline void undov(int v){ m--; pos[v]=-1; for(int i=0;i<6;i++) adj[nb[v][i]]--; }
static void reset(void){ m=0; for(int i=0;i<N;i++){pos[i]=-1;adj[i]=0;} }

static int cand[6];

static void greedy(int mode){
  while(1){
    int e=path[m-1], nc=0;
    for(int i=0;i<6;i++){ int v=nb[e][i]; if(pos[v]<0 && adj[v]==1) cand[nc++]=v; }
    if(!nc) return;
    int pick;
    if(mode==0) pick = rndi(nc);
    else if(mode==1){
      int bv=0, bc=1<<30;
      for(int i=0;i<nc;i++){
        int v=cand[i], c=0;
        for(int j=0;j<6;j++){ int w=nb[v][j]; if(pos[w]<0 && adj[w]==0) c++; }
        if(c<bc || (c==bc && rndi(2)==0)){bc=c;bv=i;}
      }
      pick=bv;
    } else {
      int bv=0, bc=-1;
      for(int i=0;i<nc;i++){
        int v=cand[i], c=0;
        for(int j=0;j<6;j++){ int w=nb[v][j]; if(pos[w]<0 && adj[w]==0) c++; }
        if(c>bc || (c==bc && rndi(2)==0)){bc=c;bv=i;}
      }
      pick=bv;
    }
    addv(cand[pick]);
  }
}

static long nodes_left;
static int bestfile_dirty=0;
static void savebest(const char*fn);
static void savebest(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<curlen;i++){
    int v=curpath[i];
    int z=v%D2, t=v/D2, y=t%D1, x=t/D1;
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
}

static void dfs(void){
  if(m>curlen){ curlen=m; memcpy(curpath,path,sizeof(int)*m); }
  if(m>bestlen){ bestlen=m; memcpy(bestpath,path,sizeof(int)*m); savebest("x"); }
  if(--nodes_left<=0) return;
  int e=path[m-1], c[6], nc=0;
  for(int i=0;i<6;i++){ int v=nb[e][i]; if(pos[v]<0 && adj[v]==1) c[nc++]=v; }
  for(int i=0;i<nc;i++){ int j=i+rndi(nc-i); int t=c[i];c[i]=c[j];c[j]=t; }
  for(int i=0;i<nc;i++){ addv(c[i]); dfs(); undov(c[i]); if(nodes_left<=0) return; }
}

int main(int argc,char**argv){
  init();
  long budget = argc>1?atol(argv[1]):2000;
  double secs = argc>2?atof(argv[2]):10.0;
  int gmode = argc>3?atoi(argv[3]):1;
  const char*out = argc>4?argv[4]:"best.txt";
  rs ^= (uint64_t)time(NULL)*2654435761u + (uint64_t)getpid()*1000003u;
  reset();
  int start = rndi(N);
  addv(start); greedy(gmode);
  curlen=m; memcpy(curpath,path,sizeof(int)*m);
  time_t t0=time(NULL);
  long iters=0;
  int maxW = 8;
  while(1){
    if((iters & 15)==0){
      if(time(NULL)-t0 >= secs) break;
    }
    iters++;
    int W;
    int r=rndi(100);
    if(r<75) W = 1+rndi(maxW);
    else W = 1+rndi(curlen/2>1?curlen/2:1);
    int L = curlen - W;
    if(L<1) L=1;
    reset();
    for(int i=0;i<L;i++) addv(curpath[i]);
    int oldlen=curlen;
    nodes_left = budget;
    dfs();
    if(curlen < oldlen - tol || (curlen<oldlen && rndi(4)==0)){
      /* revert to a fresh greedy restart */
      reset(); addv(rndi(N)); greedy(gmode);
      curlen=m; memcpy(curpath,path,sizeof(int)*m);
    }
    if((iters&255)==0) savebest(out);
  }
  savebest(out);
  printf("best %d iters %ld\n",curlen,iters);
  return 0;
}
