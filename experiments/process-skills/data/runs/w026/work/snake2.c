#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#include <unistd.h>

#define N 504
#define D0 7
#define D1 8
#define D2 9

static int nb[N][6];
static int pos[N], adj[N], path[N], m;
static int bestlen = 0, bestpath[N];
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

static int pol = 1;   /* rollout policy */
static int rndpct = 20; /* percent random moves in rollout */

static int rollout(void){
  int start = m;
  while(1){
    int e=path[m-1], nc=0, c[6];
    for(int i=0;i<6;i++){ int v=nb[e][i]; if(pos[v]<0 && adj[v]==1) c[nc++]=v; }
    if(!nc) break;
    int pick;
    if(rndi(100) < rndpct){ pick = rndi(nc); }
    else {
      int bv=0, bc=1<<30;
      for(int i=0;i<nc;i++){
        int v=c[i], cnt=0;
        for(int j=0;j<6;j++){ int w=nb[v][j]; if(pos[w]<0 && adj[w]==0) cnt++; }
        if(cnt<bc || (cnt==bc && rndi(2)==0)){bc=cnt;bv=i;}
      }
      pick=bv;
    }
    addv(c[pick]);
  }
  int res=m;
  while(m>start) undov(path[m-1]);
  return res;
}

static void savebest(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<bestlen;i++){
    int v=bestpath[i];
    int z=v%D2, t=v/D2, y=t%D1, x=t/D1;
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
}

int main(int argc,char**argv){
  init();
  double secs = argc>1?atof(argv[1]):10.0;
  int rp = argc>2?atoi(argv[2]):20;
  const char*out = argc>3?argv[3]:"best.txt";
  rndpct = rp;
  rs ^= (uint64_t)time(NULL)*2654435761u + (uint64_t)getpid()*1000003u;
  time_t t0=time(NULL);
  long runs=0;
  while(1){
    if((runs & 7)==0 && time(NULL)-t0 >= secs) break;
    runs++;
    reset();
    addv(rndi(N));
    while(1){
      int e=path[m-1], nc=0, c[6];
      for(int i=0;i<6;i++){ int v=nb[e][i]; if(pos[v]<0 && adj[v]==1) c[nc++]=v; }
      if(!nc) break;
      int bs=-1, bi=0;
      for(int i=0;i<nc;i++){
        addv(c[i]);
        int s=rollout();
        undov(c[i]);
        if(s>bs || (s==bs && rndi(2)==0)){bs=s;bi=i;}
      }
      addv(c[bi]);
      if(m>bestlen){ bestlen=m; memcpy(bestpath,path,sizeof(int)*m); savebest(out); }
    }
  }
  savebest(out);
  printf("best %d runs %ld\n",bestlen,runs);
  return 0;
}
