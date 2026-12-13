#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define N 77
#define W2 2

static uint64_t adj[N][2];
static uint64_t T2[N][2];   /* T(u) = union of N(y) for y in N(u)  (vertices sharing a common nbr with u) */
static int deg[N];
static int m;

static inline int bit(const uint64_t a[2], int i){ return (int)((a[i>>6]>>(i&63))&1ULL); }

/* validity of adding uv */
static inline int ok(int u,int v){
  /* C4: exists y in N(u) with N(y) cap N(v) nonempty  <=>  T(u) cap N(v) nonempty */
  if((T2[u][0]&adj[v][0])|(T2[u][1]&adj[v][1])) return 0;
  /* C5: w in T(u) cap T(v): x=cn(u,w), y=cn(v,w) */
  uint64_t i0=T2[u][0]&T2[v][0], i1=T2[u][1]&T2[v][1];
  while(i0|i1){
    int w;
    if(i0){ w=__builtin_ctzll(i0); i0&=i0-1; }
    else { w=64+__builtin_ctzll(i1); i1&=i1-1; }
    if(w==u||w==v) continue;
    uint64_t a0=adj[u][0]&adj[w][0], a1=adj[u][1]&adj[w][1];
    int x = a0? __builtin_ctzll(a0) : 64+__builtin_ctzll(a1);
    uint64_t b0=adj[v][0]&adj[w][0], b1=adj[v][1]&adj[w][1];
    int y = b0? __builtin_ctzll(b0) : 64+__builtin_ctzll(b1);
    if(x!=y && x!=v && y!=u) return 0;
  }
  return 1;
}

static void rebuild_T(int u){
  uint64_t t0=0,t1=0;
  uint64_t a0=adj[u][0],a1=adj[u][1];
  while(a0|a1){
    int y;
    if(a0){ y=__builtin_ctzll(a0); a0&=a0-1; }
    else { y=64+__builtin_ctzll(a1); a1&=a1-1; }
    t0|=adj[y][0]; t1|=adj[y][1];
  }
  T2[u][0]=t0; T2[u][1]=t1;
}

static void add_edge(int u,int v){
  adj[u][v>>6]|=1ULL<<(v&63); adj[v][u>>6]|=1ULL<<(u&63);
  deg[u]++; deg[v]++; m++;
  /* T2[y] |= adj[a] for y in N(a) ; T2[y] |= adj[b] for y in N(b) */
  for(int w=0;w<N;w++) if(bit(adj[u],w)){ T2[w][0]|=adj[u][0]; T2[w][1]|=adj[u][1]; }
  for(int w=0;w<N;w++) if(bit(adj[v],w)){ T2[w][0]|=adj[v][0]; T2[w][1]|=adj[v][1]; }
}

static void del_edge(int u,int v){
  /* collect affected */
  int aff[N], na=0;
  for(int w=0;w<N;w++) if(bit(adj[u],w)) aff[na++]=w;
  for(int w=0;w<N;w++) if(bit(adj[v],w)){ int f=0; for(int i=0;i<na;i++) if(aff[i]==w){f=1;break;} if(!f) aff[na++]=w; }
  adj[u][v>>6]&=~(1ULL<<(v&63)); adj[v][u>>6]&=~(1ULL<<(u&63));
  deg[u]--; deg[v]--; m--;
  for(int i=0;i<na;i++) rebuild_T(aff[i]);
}

static void clear_all(void){
  memset(adj,0,sizeof(adj)); memset(T2,0,sizeof(T2)); memset(deg,0,sizeof(deg)); m=0;
}

static void save_edges(int E[][2], int *cnt){
  *cnt=0;
  for(int u=0;u<N;u++)for(int v=u+1;v<N;v++) if(bit(adj[u],v)){ E[*cnt][0]=u; E[*cnt][1]=v; (*cnt)++; }
}
static void dump_edges(const char*path,int E[][2],int cnt){
  FILE*f=fopen(path,"w");
  for(int i=0;i<cnt;i++) fprintf(f,"%d %d\n",E[i][0],E[i][1]);
  fclose(f);
}

static int perms[3000][2];
static int pcnt;
static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int n){ return (int)(rnd()%(unsigned)n); }

static int addedL[3000][2]; static int addedC;
static int greedy_fill(int maxpass){
  int added=0;
  for(int pass=0; pass<maxpass; pass++){
    pcnt=0;
    for(int u=0;u<N;u++)for(int v=u+1;v<N;v++) if(!bit(adj[u],v)){ perms[pcnt][0]=u; perms[pcnt][1]=v; pcnt++; }
    if(pcnt==0) break;
    for(int i=pcnt-1;i>0;i--){ int j=rndint(i+1); int a=perms[i][0],b=perms[i][1]; perms[i][0]=perms[j][0]; perms[i][1]=perms[j][1]; perms[j][0]=a; perms[j][1]=b; }
    int cnt=0;
    for(int i=0;i<pcnt;i++){
      int u=perms[i][0],v=perms[i][1];
      if(ok(u,v)){ add_edge(u,v); addedL[addedC][0]=u; addedL[addedC][1]=v; addedC++; cnt++; }
    }
    added+=cnt;
    if(cnt==0) break;
  }
  return added;
}

int main(int argc,char**argv){
  rs = 0x9E3779B97F4A7C15ULL;
  if(argc>1) rs = strtoull(argv[1],0,10)*2654435761ULL + 12345;
  double tlim = argc>2? atof(argv[2]) : 10.0;
  const char*out = argc>3? argv[3] : "/work/best.txt";
  const char*seedf = argc>4? argv[4] : 0;

  clock_t t0=clock();
  int best[3000][2], bestcnt=0;

  clear_all();
  if(seedf){
    FILE*f=fopen(seedf,"r"); int a,b;
    while(fscanf(f,"%d %d",&a,&b)==2) add_edge(a,b);
    fclose(f);
  }
  addedC=0; greedy_fill(30);
  save_edges(best,&bestcnt);
  printf("init %d\n",bestcnt); fflush(stdout);
  dump_edges(out,best,bestcnt);

  int curcnt=bestcnt;
  long iters=0;
  int remL[16][2];
  int lastimp=0;
  while(1){
    iters++;
    if((iters&63)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC > tlim) break;
    int nr;
    int strat=rndint(100);
    if(strat<60) nr=1+rndint(4);
    else if(strat<85) nr=1+rndint(8);
    else nr=1+rndint(12);
    int nrem=0;
    for(int k=0;k<nr && m>0;k++){
      int u=rndint(N);
      int found=-1, cntd=0;
      for(int v=0;v<N;v++) if(bit(adj[u],v)){ cntd++; if(rndint(cntd)==0) found=v; }
      if(found<0) continue;
      del_edge(u,found); remL[nrem][0]=u; remL[nrem][1]=found; nrem++;
    }
    addedC=0;
    greedy_fill(30);
    int nm=m;
    if(nm>bestcnt){
      bestcnt=nm; save_edges(best,&bestcnt);
      dump_edges(out,best,bestcnt);
      printf("best %d (iter %ld)\n",bestcnt,iters); fflush(stdout);
      lastimp=iters;
    }
    int accept = (nm>=curcnt) || (rndint(1000)<20);
    if(accept){ curcnt=nm; }
    else {
      for(int i=0;i<addedC;i++) del_edge(addedL[i][0],addedL[i][1]);
      for(int i=0;i<nrem;i++) add_edge(remL[i][0],remL[i][1]);
    }
    if(iters-lastimp>400000){ /* restart from best */
      clear_all();
      for(int i=0;i<bestcnt;i++) add_edge(best[i][0],best[i][1]);
      curcnt=m; lastimp=iters;
    }
  }
  printf("final best %d iters %ld\n",bestcnt,iters);
  return 0;
}
