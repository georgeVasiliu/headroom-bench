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
static int avail;
static long long nodes, nodecap;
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
static inline void addv(int v){
  int i; inpath[v]=1; if(bc[v]==0) avail--;
  for(i=0;i<6;i++){ int u=adj[v][i]; if(bc[u]==0) avail--; bc[u]++; }
}
static inline void remv(int v){
  int i; for(i=0;i<6;i++){ int u=adj[v][i]; bc[u]--; if(bc[u]==0) avail++; }
  inpath[v]=0; if(bc[v]==0) avail++;
}
static void reset(void){ memset(inpath,0,sizeof(int)*N); memset(bc,0,sizeof(int)*N); plen=0; avail=N; }
static void savebest(const char *fn){
  FILE *f=fopen(fn,"w"); int i;
  for(i=0;i<blen;i++){
    int v=best[i]; int z=v%NZ; int t=v/NZ; int y=t%NY; int x=t/NY;
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
}
static void dfs(void){
  int i,cand[6],nc=0;
  nodes++;
  if(plen>blen){ blen=plen; memcpy(best,path,sizeof(int)*plen); }
  if(plen+avail<=blen) return;
  if(nodes>nodecap) return;
  { int v=path[plen-1];
    for(i=0;i<6;i++){ int u=adj[v][i]; if(!inpath[u]&&bc[u]==1) cand[nc++]=u; }
  }
  /* shuffle */
  for(i=nc-1;i>0;i--){ int j=rnd()%(unsigned)(i+1); int t=cand[i]; cand[i]=cand[j]; cand[j]=t; }
  for(i=0;i<nc;i++){
    int u=cand[i];
    addv(u); path[plen++]=u;
    dfs();
    plen--; remv(u);
    if(nodes>nodecap) return;
  }
}

int main(int argc,char**argv){
  double tl = argc>1?atof(argv[1]):10.0;
  nodecap = argc>2?atoll(argv[2]):2000000000LL;
  int seed = argc>3?atoi(argv[3]):12345;
  rs ^= (unsigned long long)seed*2654435761u;
  build();
  clock_t t0=clock();
  reset(); blen=0;
  long long restarts=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < tl){
    reset(); restarts++; nodes=0;
    int s=rnd()%N;
    addv(s); path[plen++]=s;
    dfs();
    if(blen>=N) break;
  }
  printf("best=%d restarts=%lld nodes=%lld\n",blen,restarts,nodes);
  savebest("/work/best.txt");
  return 0;
}
