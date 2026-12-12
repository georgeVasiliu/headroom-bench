#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)

static int adj[N][6];
static int dir[6][3];
static int inpath[N], bc[N];
static int path[N], plen;
static int best[N], blen;
static int w[6];
static int eps; /* percent chance of uniform random instead of weighted */
static unsigned long long rs = 88172645463325252ULL;
static inline unsigned rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>32); }
static inline int vid(int x,int y,int z){ return (x*NY+y)*NZ+z; }

static void build(void){
  int x,y,z;
  for(x=0;x<NX;x++)for(y=0;y<NY;y++)for(z=0;z<NZ;z++){
    int v=vid(x,y,z), c=0;
    adj[v][c++]=vid((x+1)%NX,y,z); adj[v][c++]=vid((x+NX-1)%NX,y,z);
    adj[v][c++]=vid(x,(y+1)%NY,z); adj[v][c++]=vid(x,(y+NY-1)%NY,z);
    adj[v][c++]=vid(x,y,(z+1)%NZ); adj[v][c++]=vid(x,y,(z+NZ-1)%NZ);
  }
  { int d[6][3]={{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
    memcpy(dir,d,sizeof(d)); }
}
static inline void addv(int v){ int i; inpath[v]=1; for(i=0;i<6;i++) bc[adj[v][i]]++; }
static inline void remv(int v){ int i; for(i=0;i<6;i++) bc[adj[v][i]]--; inpath[v]=0; }
static void reset(void){ memset(inpath,0,sizeof(int)*N); memset(bc,0,sizeof(int)*N); plen=0; }
static void savebest(const char *fn){
  FILE *f=fopen(fn,"w"); int i;
  for(i=0;i<blen;i++){ int v=best[i]; int z=v%NZ,t=v/NZ,y=t%NY,x=t/NY; fprintf(f,"%d %d %d\n",x,y,z); }
  fclose(f);
}
static void newweights(void){ int i,j; for(i=0;i<6;i++) w[i]=i;
  for(i=5;i>0;i--){ j=rnd()%(unsigned)(i+1); int t=w[i];w[i]=w[j];w[j]=t; } }

static int extend(void){
  while(1){
    int v=path[plen-1], i, cand[6], ci[6], nc=0;
    for(i=0;i<6;i++){ int u=adj[v][i]; if(!inpath[u]&&bc[u]==1){ ci[nc]=i; cand[nc++]=u; } }
    if(nc==0) return plen;
    int pick;
    if((int)(rnd()%100)<eps) pick=cand[rnd()%nc];
    else {
      int j,bj=0,bw=-1;
      for(j=0;j<nc;j++){ if(w[ci[j]]>bw){bw=w[ci[j]];bj=j;} }
      pick=cand[bj];
    }
    addv(pick); path[plen++]=pick;
  }
}

int main(int argc,char**argv){
  double tl=argc>1?atof(argv[1]):10.0;
  eps=argc>2?atoi(argv[2]):0;
  int seed=argc>3?atoi(argv[3]):1;
  rs^=(unsigned long long)seed*2654435761u;
  build();
  clock_t t0=clock();
  reset(); blen=0;
  long long iters=0;
  newweights();
  { int s=rnd()%N; addv(s); path[plen++]=s; extend(); memcpy(best,path,sizeof(int)*plen); blen=plen; }
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tl){
    iters++;
    if(blen>=N) break;
    int lo=blen*2/5; if(lo<1)lo=1;
    int k=lo+(int)(rnd()%(unsigned)(blen-lo+1));
    if((rnd()%100)==0){ reset(); int s=rnd()%N; addv(s); path[plen++]=s; newweights(); }
    else { while(plen>k){ plen--; remv(path[plen]); } if((rnd()%20)==0) newweights(); }
    extend();
    if(plen>blen){ blen=plen; memcpy(best,path,sizeof(int)*plen); savebest("/work/best.txt"); }
  }
  printf("best=%d iters=%lld\n",blen,iters);
  savebest("/work/best.txt");
  return 0;
}
