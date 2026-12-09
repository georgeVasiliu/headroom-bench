#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define N 77

static uint64_t adj[N][2];
static uint8_t cn[N][N];
static int deg[N];
static int m;

static inline int bit(const uint64_t a[2], int i){ return (int)((a[i>>6]>>(i&63))&1ULL); }

static int ok(int u,int v){
  /* C4 through uv: exists y in N(u) with N(y) cap N(v) != empty */
  {
    uint64_t m0=adj[v][0], m1=adj[v][1];
    for(int w=0;w<N;w++) if(bit(adj[u],w)){
      if((adj[w][0]&m0)|(adj[w][1]&m1)) return 0;
    }
  }
  for(int w=0;w<N;w++){
    int x=cn[u][w];
    if(!x) continue;
    int y=cn[v][w];
    if(!y) continue;
    x--; y--;
    if(x!=y && x!=v && y!=u) return 0;
  }
  return 1;
}

static void add_edge(int u,int v){
  adj[u][v>>6]|=1ULL<<(v&63); adj[v][u>>6]|=1ULL<<(u&63);
  deg[u]++; deg[v]++; m++;
  for(int w=0;w<N;w++){
    if(w!=v && bit(adj[u],w)){ cn[w][v]=u+1; cn[v][w]=u+1; }
  }
  for(int w=0;w<N;w++){
    if(w!=u && bit(adj[v],w)){ cn[w][u]=v+1; cn[u][w]=v+1; }
  }
}

static void del_edge(int u,int v){
  adj[u][v>>6]&=~(1ULL<<(v&63)); adj[v][u>>6]&=~(1ULL<<(u&63));
  deg[u]--; deg[v]--; m--;
  for(int w=0;w<N;w++){
    if(w!=v && bit(adj[u],w)){ cn[w][v]=0; cn[v][w]=0; }
  }
  for(int w=0;w<N;w++){
    if(w!=u && bit(adj[v],w)){ cn[w][u]=0; cn[u][w]=0; }
  }
}

static void clear_all(void){
  memset(adj,0,sizeof(adj)); memset(cn,0,sizeof(cn)); memset(deg,0,sizeof(deg)); m=0;
}

static void dump(const char*path){
  FILE*f=fopen(path,"w");
  for(int u=0;u<N;u++)for(int v=u+1;v<N;v++) if(bit(adj[u],v)) fprintf(f,"%d %d\n",u,v);
  fclose(f);
}
static void dump_edges(const char*path,int E[][2],int cnt){
  FILE*f=fopen(path,"w");
  for(int i=0;i<cnt;i++) fprintf(f,"%d %d\n",E[i][0],E[i][1]);
  fclose(f);
}
static void save_edges(int E[][2], int *cnt){
  *cnt=0;
  for(int u=0;u<N;u++)for(int v=u+1;v<N;v++) if(bit(adj[u],v)){ E[*cnt][0]=u; E[*cnt][1]=v; (*cnt)++; }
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
  int remL[8][2];
  while(1){
    iters++;
    if((iters&63)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC > tlim) break;
    int nr = 1 + rndint(4);
    int nrem=0;
    for(int k=0;k<nr && m>0;k++){
      int u=rndint(N);
      int found=-1, cntd=0;
      for(int v=0;v<N;v++) if(bit(adj[u],v)){ cntd++; if(rndint(cntd)==0) found=v; }
      if(found<0){ continue; }
      del_edge(u,found); remL[nrem][0]=u; remL[nrem][1]=found; nrem++;
    }
    addedC=0;
    greedy_fill(30);
    int nm=m;
    if(nm>bestcnt){
      bestcnt=nm; save_edges(best,&bestcnt);
      dump_edges(out,best,bestcnt);
      printf("best %d (iter %ld)\n",bestcnt,iters); fflush(stdout);
    }
    int accept = (nm>=curcnt) || (rndint(1000)<30);
    if(accept){ curcnt=nm; }
    else {
      for(int i=0;i<addedC;i++) del_edge(addedL[i][0],addedL[i][1]);
      for(int i=0;i<nrem;i++) add_edge(remL[i][0],remL[i][1]);
    }
  }
  printf("final best %d iters %ld\n",bestcnt,iters);
  return 0;
}
