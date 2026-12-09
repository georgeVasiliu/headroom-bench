#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define N 77
#define W 2
typedef uint64_t u64;
static u64 adj[N][W], cns[N][W];
static int deg[N];
static int eu[2048], ev[2048];
static int pos[N][N];
static int m;
static unsigned long long rngstate = 88172645463325252ULL;
static inline u64 rnd(){ rngstate ^= rngstate<<13; rngstate ^= rngstate>>7; rngstate ^= rngstate<<17; return rngstate; }
#define BIT(i) (1ULL<<((i)&63))
#define WI(i) ((i)>>6)
static inline int has(const u64 *s,int i){ return (s[WI(i)]>>((i)&63))&1; }

static inline int can_add(int u,int v){
  if(has(adj[u],v)) return 0;
  u64 au0=adj[u][0],au1=adj[u][1];
  u64 s0=au0,s1=au1;
  u64 bv0=adj[v][0],bv1=adj[v][1];
  while(s0){ int y=__builtin_ctzll(s0); s0&=s0-1; if((adj[y][0]&bv0)|(adj[y][1]&bv1)) return 0; }
  while(s1){ int y=64+__builtin_ctzll(s1); s1&=s1-1; if((adj[y][0]&bv0)|(adj[y][1]&bv1)) return 0; }
  s0=au0;s1=au1;
  while(s0){ int y=__builtin_ctzll(s0); s0&=s0-1;
     if(has(adj[y],v)) continue;
     if((bv0&cns[y][0]&~au0)|(bv1&cns[y][1]&~au1)) return 0; }
  while(s1){ int y=64+__builtin_ctzll(s1); s1&=s1-1;
     if(has(adj[y],v)) continue;
     if((bv0&cns[y][0]&~au0)|(bv1&cns[y][1]&~au1)) return 0; }
  return 1;
}

static inline void add(int u,int v){
  u64 Nu0=adj[u][0],Nu1=adj[u][1],Nv0=adj[v][0],Nv1=adj[v][1];
  u64 bu=BIT(u), bv=BIT(v);
  u64 s0=Nu0,s1=Nu1;
  while(s0){ int a=__builtin_ctzll(s0); s0&=s0-1; cns[a][WI(v)]|=bv; }
  while(s1){ int a=64+__builtin_ctzll(s1); s1&=s1-1; cns[a][WI(v)]|=bv; }
  cns[v][0]|=Nu0; cns[v][1]|=Nu1;
  s0=Nv0;s1=Nv1;
  while(s0){ int b=__builtin_ctzll(s0); s0&=s0-1; cns[b][WI(u)]|=bu; }
  while(s1){ int b=64+__builtin_ctzll(s1); s1&=s1-1; cns[b][WI(u)]|=bu; }
  cns[u][0]|=Nv0; cns[u][1]|=Nv1;
  adj[u][WI(v)]|=bv; adj[v][WI(u)]|=bu;
  deg[u]++; deg[v]++;
  eu[m]=u; ev[m]=v; pos[u][v]=pos[v][u]=m; m++;
}

static inline void rem(int idx){
  int u=eu[idx], v=ev[idx];
  u64 Nu0=adj[u][0],Nu1=adj[u][1],Nv0=adj[v][0],Nv1=adj[v][1];
  u64 bu=BIT(u), bv=BIT(v);
  adj[u][WI(v)]&=~bv; adj[v][WI(u)]&=~bu;
  u64 s0=Nu0,s1=Nu1;
  while(s0){ int a=__builtin_ctzll(s0); s0&=s0-1; if(a==v) continue; cns[a][WI(v)]&=~bv; }
  while(s1){ int a=64+__builtin_ctzll(s1); s1&=s1-1; if(a==v) continue; cns[a][WI(v)]&=~bv; }
  cns[v][0]&=~Nu0; cns[v][1]&=~Nu1;
  s0=Nv0;s1=Nv1;
  while(s0){ int b=__builtin_ctzll(s0); s0&=s0-1; if(b==u) continue; cns[b][WI(u)]&=~bu; }
  while(s1){ int b=64+__builtin_ctzll(s1); s1&=s1-1; if(b==u) continue; cns[b][WI(u)]&=~bu; }
  cns[u][0]&=~Nv0; cns[u][1]&=~Nv1;
  deg[u]--; deg[v]--;
  m--;
  int lu=eu[m], lv=ev[m];
  eu[idx]=lu; ev[idx]=lv; pos[lu][lv]=pos[lv][lu]=idx;
}

static void clearall(void){
  memset(adj,0,sizeof(adj)); memset(cns,0,sizeof(cns));
  memset(deg,0,sizeof(deg)); memset(pos,0xff,sizeof(pos)); m=0;
}

static int pu[3000], pv[3000];
static int npairs;
static void initpairs(void){
  npairs=0;
  for(int u=0;u<N;u++) for(int v=u+1;v<N;v++){ pu[npairs]=u; pv[npairs]=v; npairs++; }
}
static void shufflepairs(void){
  for(int i=npairs-1;i>0;i--){ int j=rnd()%(i+1); int t=pu[i];pu[i]=pu[j];pu[j]=t; t=pv[i];pv[i]=pv[j];pv[j]=t; }
}

static int best=0;
static void save(const char*path){
  FILE*f=fopen(path,"w");
  for(int i=0;i<m;i++) fprintf(f,"%d %d\n",eu[i],ev[i]);
  fclose(f);
}

static int fill(void){
  int added=0;
  int again=1;
  while(again){
    again=0;
    shufflepairs();
    for(int i=0;i<npairs;i++){
      int u=pu[i],v=pv[i];
      if(can_add(u,v)){ add(u,v); added++; again=1; }
    }
  }
  return added;
}


static int su[2048], sv[2048], sm;
static void snapshot(void){ sm=m; memcpy(su,eu,sizeof(int)*m); memcpy(sv,ev,sizeof(int)*m); }
static void restore(void){
  clearall();
  for(int i=0;i<sm;i++) add(su[i],sv[i]);
}

int main(int argc,char**argv){
  long long iters = argc>1? atoll(argv[1]) : 1000;
  double tlim = argc>2? atof(argv[2]) : 10.0;
  if(argc>3) rngstate = (unsigned long long)atoll(argv[3])*2654435761ULL+12345;
  initpairs();
  clock_t t0=clock();
  long long it=0;
  for(it=0; it<iters; it++){
    if(((double)(clock()-t0))/CLOCKS_PER_SEC > tlim) break;
    clearall();
    fill();
    if(m>best){ best=m; save("/work/best.txt"); fprintf(stderr,"iter %lld best %d\n",it,best); fflush(stderr);}
    int cur=m;
    int fails=0;
    while(fails<300){
      snapshot();
      int k=1+(rnd()%4);
      if(sm<=k) break;
      int idxs[8];
      for(int j=0;j<k;j++){
        int ok,r;
        do{ r=rnd()%sm; ok=1; for(int q=0;q<j;q++) if(idxs[q]==r) ok=0; }while(!ok);
        idxs[j]=r;
      }
      // sort desc
      for(int a=0;a<k;a++) for(int b=a+1;b<k;b++) if(idxs[b]>idxs[a]){int t=idxs[a];idxs[a]=idxs[b];idxs[b]=t;}
      for(int j=0;j<k;j++) rem(idxs[j]);
      fill();
      if(m>=sm){
        if(m>best){ best=m; save("/work/best.txt"); fprintf(stderr,"iter %lld best %d\n",it,best); fflush(stderr);}
        fails=0;
      } else { restore(); fails++; }
    }
  }
  fprintf(stderr,"done iters=%lld best=%d\n",it,best);
  return 0;
}
