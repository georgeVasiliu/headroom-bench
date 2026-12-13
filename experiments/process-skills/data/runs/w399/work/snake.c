#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)

static int adj[N][6];
static int inpath[N];
static int bc[N];
static int path[N], plen;
static int best[N], blen;
static unsigned long long rs = 88172645463325252ULL;
static inline unsigned rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>32); }

static inline int vid(int x,int y,int z){ return (x*NY+y)*NZ+z; }

static void build(void){
  int x,y,z,k;
  for(x=0;x<NX;x++)for(y=0;y<NY;y++)for(z=0;z<NZ;z++){
    int v=vid(x,y,z), c=0;
    adj[v][c++]=vid((x+1)%NX,y,z); adj[v][c++]=vid((x+NX-1)%NX,y,z);
    adj[v][c++]=vid(x,(y+1)%NY,z); adj[v][c++]=vid(x,(y+NY-1)%NY,z);
    adj[v][c++]=vid(x,y,(z+1)%NZ); adj[v][c++]=vid(x,y,(z+NZ-1)%NZ);
  }
}

static inline void addv(int v){ int i; inpath[v]=1; for(i=0;i<6;i++) bc[adj[v][i]]++; }
static inline void remv(int v){ int i; for(i=0;i<6;i++) bc[adj[v][i]]--; inpath[v]=0; }

static void reset(void){ memset(inpath,0,sizeof(int)*N); memset(bc,0,sizeof(int)*N); plen=0; }

/* mode: 0 uniform, 1 warnsdorff-min, 2 warnsdorff-max */
static int extend(int mode){
  while(1){
    int v=path[plen-1], i, cand[6], nc=0;
    for(i=0;i<6;i++){ int u=adj[v][i]; if(!inpath[u]&&bc[u]==1) cand[nc++]=u; }
    if(nc==0) return plen;
    int pick;
    if(mode==0){ pick=cand[rnd()%nc]; }
    else {
      int bestsc=-1, besti=0;
      int j;
      for(j=0;j<nc;j++){
        int u=cand[j], cnt=0, t;
        for(t=0;t<6;t++){ int w=adj[u][t]; if(!inpath[w]&&bc[w]==0) cnt++; }
        if(mode==1){ if(bestsc<0||cnt<bestsc){bestsc=cnt;besti=j;} }
        else { if(cnt>bestsc){bestsc=cnt;besti=j;} }
      }
      /* sometimes random among ties */
      pick=cand[besti];
    }
    addv(pick); path[plen++]=pick;
  }
}

static void savebest(const char *fn){
  FILE *f=fopen(fn,"w"); int i;
  for(i=0;i<blen;i++){
    int v=best[i]; int z=v%NZ; int t=v/NZ; int y=t%NY; int x=t/NY;
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
}

int main(int argc,char**argv){
  double tl = argc>1?atof(argv[1]):10.0;
  int mode = argc>2?atoi(argv[2]):1;
  int seed = argc>3?atoi(argv[3]):12345;
  rs ^= (unsigned long long)seed*2654435761u;
  build();
  clock_t t0=clock();
  reset();
  long long iters=0, restarts=0;
  /* initial: random start greedy */
  { int s=rnd()%N; addv(s); path[plen++]=s; extend(mode); }
  memcpy(best,path,sizeof(int)*plen); blen=plen;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < tl){
    iters++;
    if(blen>=N) break;
    /* choose prefix length */
    int lo = blen*3/5; if(lo<1) lo=1;
    int k = lo + (int)(rnd()%(unsigned)(blen-lo+1));  /* prefix length k, 1<=k<=blen */
    if(k<1) k=1;
    if((rnd()%1000)==0){ /* full restart */
      reset(); restarts++;
      int s=rnd()%N; addv(s); path[plen++]=s;
    } else {
      while(plen>k){ plen--; remv(path[plen]); }
    }
    extend(mode);
    if(plen>blen){ blen=plen; memcpy(best,path,sizeof(int)*plen); savebest("/work/best.txt"); }
  }
  printf("best=%d iters=%lld restarts=%lld\n",blen,iters,restarts);
  savebest("/work/best.txt");
  return 0;
}
