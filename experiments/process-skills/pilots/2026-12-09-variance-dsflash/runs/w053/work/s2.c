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
static int epos[N][N];
static int m;
static unsigned long long rs = 88172645463325252ULL;
static inline u64 rnd(){ rs ^= rs<<13; rs ^= rs>>7; rs ^= rs<<17; return rs; }
static inline u64 rnd64(){ return (rnd()<<32)^rnd(); }
#define BIT(i) (1ULL<<((i)&63))
#define WI(i) ((i)>>6)
static inline int has(const u64 *s,int i){ return (s[WI(i)]>>((i)&63))&1; }

static inline int can_add(int u,int v){
  if(has(adj[u],v)) return 0;
  u64 au0=adj[u][0],au1=adj[u][1],bv0=adj[v][0],bv1=adj[v][1];
  u64 s0=au0,s1=au1;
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
  eu[m]=u; ev[m]=v; epos[u][v]=epos[v][u]=m; m++;
}

static inline void remidx(int idx){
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
  eu[idx]=lu; ev[idx]=lv; epos[lu][lv]=epos[lv][lu]=idx;
}
static inline void rem(int u,int v){ remidx(epos[u][v]); }

static void clearall(void){
  memset(adj,0,sizeof(adj)); memset(cns,0,sizeof(cns));
  memset(deg,0,sizeof(deg)); memset(epos,0xff,sizeof(epos)); m=0;
}

static int pu[3000], pv[3000], npairs;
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
static void fill(void){
  int again=1;
  while(again){
    again=0;
    shufflepairs();
    for(int i=0;i<npairs;i++){
      int u=pu[i],v=pv[i];
      if(can_add(u,v)){ add(u,v); again=1; }
    }
  }
}
// find a conflict witness for adding (u,v); store edges to consider removing
static int findconflict(int u,int v,int*ou,int*ov,int maxk){
  int k=0;
  u64 au0=adj[u][0],au1=adj[u][1],bv0=adj[v][0],bv1=adj[v][1];
  u64 s0=au0,s1=au1;
  while(s0){ int y=__builtin_ctzll(s0); s0&=s0-1;
    u64 t0=adj[y][0]&bv0,t1=adj[y][1]&bv1;
    while(t0){ int x=__builtin_ctzll(t0); t0&=t0-1; if(k<maxk){ou[k]=y;ov[k]=x;k++;} }
    while(t1){ int x=64+__builtin_ctzll(t1); t1&=t1-1; if(k<maxk){ou[k]=y;ov[k]=x;k++;} }
  }
  while(s1){ int y=64+__builtin_ctzll(s1); s1&=s1-1;
    u64 t0=adj[y][0]&bv0,t1=adj[y][1]&bv1;
    while(t0){ int x=__builtin_ctzll(t0); t0&=t0-1; if(k<maxk){ou[k]=y;ov[k]=x;k++;} }
    while(t1){ int x=64+__builtin_ctzll(t1); t1&=t1-1; if(k<maxk){ou[k]=y;ov[k]=x;k++;} }
  }
  if(k>0) return k;
  s0=au0;s1=au1;
  while(s0){ int y=__builtin_ctzll(s0); s0&=s0-1;
     if(has(adj[y],v)) continue;
     u64 t0=bv0&cns[y][0]&~au0, t1=bv1&cns[y][1]&~au1;
     while(t0){ int z=__builtin_ctzll(t0); t0&=t0-1;
        // x = common neighbor of y,z
        u64 q0=adj[y][0]&adj[z][0], q1=adj[y][1]&adj[z][1];
        if(q0){ int x=__builtin_ctzll(q0); if(k<maxk){ou[k]=y;ov[k]=x;k++;} }
        else if(q1){ int x=64+__builtin_ctzll(q1); if(k<maxk){ou[k]=y;ov[k]=x;k++;} }
     }
     while(t1){ int z=64+__builtin_ctzll(t1); t1&=t1-1;
        u64 q0=adj[y][0]&adj[z][0], q1=adj[y][1]&adj[z][1];
        if(q0){ int x=__builtin_ctzll(q0); if(k<maxk){ou[k]=y;ov[k]=x;k++;} }
        else if(q1){ int x=64+__builtin_ctzll(q1); if(k<maxk){ou[k]=y;ov[k]=x;k++;} }
     }
  }
  while(s1){ int y=64+__builtin_ctzll(s1); s1&=s1-1;
     if(has(adj[y],v)) continue;
     u64 t0=bv0&cns[y][0]&~au0, t1=bv1&cns[y][1]&~au1;
     while(t0){ int z=__builtin_ctzll(t0); t0&=t0-1;
        u64 q0=adj[y][0]&adj[z][0], q1=adj[y][1]&adj[z][1];
        if(q0){ int x=__builtin_ctzll(q0); if(k<maxk){ou[k]=y;ov[k]=x;k++;} }
        else if(q1){ int x=64+__builtin_ctzll(q1); if(k<maxk){ou[k]=y;ov[k]=x;k++;} }
     }
     while(t1){ int z=64+__builtin_ctzll(t1); t1&=t1-1;
        u64 q0=adj[y][0]&adj[z][0], q1=adj[y][1]&adj[z][1];
        if(q0){ int x=__builtin_ctzll(q0); if(k<maxk){ou[k]=y;ov[k]=x;k++;} }
        else if(q1){ int x=64+__builtin_ctzll(q1); if(k<maxk){ou[k]=y;ov[k]=x;k++;} }
     }
  }
  return k;
}

static int cu[16],cv[16];
// attempt to add (u,v) possibly by removing one conflicting edge. returns 1 if added
static int tryadd(int u,int v){
  if(has(adj[u],v)) return 0;
  if(can_add(u,v)){ add(u,v); return 1; }
  int k=findconflict(u,v,cu,cv,16);
  if(k==0) return 0;
  int start=rnd()%k;
  for(int t=0;t<k;t++){
    int i=(start+t)%k;
    int a=cu[i],b=cv[i];
    if(!has(adj[a],b)) continue;
    rem(a,b);
    if(can_add(u,v)){ add(u,v); return 1; }
    add(a,b);
  }
  return 0;
}

int main(int argc,char**argv){
  double tlim = argc>1? atof(argv[1]) : 10.0;
  if(argc>2) rs = (unsigned long long)atoll(argv[2])*2654435761ULL+12345;
  const char*outpath = argc>3? argv[3] : "/work/best.txt";
  initpairs();
  clock_t t0=clock();
  long long sweep=0;
  while(1){
    if(((double)(clock()-t0))/CLOCKS_PER_SEC > tlim) break;
    clearall();
    fill();
    if(m>best){ best=m; save(outpath); fprintf(stderr,"sweep %lld best %d\n",sweep,best); fflush(stderr);}
    int cur=m;
    long long since=0;
    while(since<400000){
      if(((double)(clock()-t0))/CLOCKS_PER_SEC > tlim) break;
      since++;
      int u=(int)(rnd64()%N), v=(int)(rnd64()%N);
      if(u==v) continue;
      if(u>v){int t=u;u=v;v=t;}
      if(tryadd(u,v)){ fill(); }
      if(m>best){ best=m; save(outpath); fprintf(stderr,"sweep %lld best %d\n",sweep,best); fflush(stderr); since=0; }
      if(since>3000 && (since%2000)==0){
        // kick
        int k=1+(rnd()%4);
        for(int j=0;j<k && m>0;j++) remidx(rnd()%m);
        fill();
      }
    }
    sweep++;
  }
  fprintf(stderr,"done best=%d\n",best);
  return 0;
}
