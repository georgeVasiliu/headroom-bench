#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#define N 77
#define W 2
typedef uint64_t u64;
typedef struct { u64 adj[N][W], cns[N][W]; int deg[N]; int eu[2048], ev[2048]; int epos[N][N]; int m; } State;
static State S, C, B;
static unsigned long long rs=88172645463325252ULL;
static inline u64 rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
#define BIT(i) (1ULL<<((i)&63))
#define WI(i) ((i)>>6)
static inline int has(const u64*s,int i){ return (s[WI(i)]>>((i)&63))&1; }
#define adj S.adj
#define cns S.cns
static inline int can_add(int u,int v){
  if(has(adj[u],v)) return 0;
  u64 au0=adj[u][0],au1=adj[u][1],bv0=adj[v][0],bv1=adj[v][1];
  u64 s0=au0,s1=au1;
  while(s0){int y=__builtin_ctzll(s0);s0&=s0-1;if((adj[y][0]&bv0)|(adj[y][1]&bv1))return 0;}
  while(s1){int y=64+__builtin_ctzll(s1);s1&=s1-1;if((adj[y][0]&bv0)|(adj[y][1]&bv1))return 0;}
  s0=au0;s1=au1;
  while(s0){int y=__builtin_ctzll(s0);s0&=s0-1;if(has(adj[y],v))continue;if((bv0&cns[y][0]&~au0)|(bv1&cns[y][1]&~au1))return 0;}
  while(s1){int y=64+__builtin_ctzll(s1);s1&=s1-1;if(has(adj[y],v))continue;if((bv0&cns[y][0]&~au0)|(bv1&cns[y][1]&~au1))return 0;}
  return 1;
}
static inline void add(int u,int v){
  u64 Nu0=adj[u][0],Nu1=adj[u][1],Nv0=adj[v][0],Nv1=adj[v][1],bu=BIT(u),bv=BIT(v);
  u64 s0=Nu0,s1=Nu1;
  while(s0){int a=__builtin_ctzll(s0);s0&=s0-1;cns[a][WI(v)]|=bv;}
  while(s1){int a=64+__builtin_ctzll(s1);s1&=s1-1;cns[a][WI(v)]|=bv;}
  cns[v][0]|=Nu0;cns[v][1]|=Nu1;
  s0=Nv0;s1=Nv1;
  while(s0){int b=__builtin_ctzll(s0);s0&=s0-1;cns[b][WI(u)]|=bu;}
  while(s1){int b=64+__builtin_ctzll(s1);s1&=s1-1;cns[b][WI(u)]|=bu;}
  cns[u][0]|=Nv0;cns[u][1]|=Nv1;
  adj[u][WI(v)]|=bv;adj[v][WI(u)]|=bu;S.deg[u]++;S.deg[v]++;
  S.eu[S.m]=u;S.ev[S.m]=v;S.epos[u][v]=S.epos[v][u]=S.m;S.m++;
}
static inline void remidx(int idx){
  int u=S.eu[idx],v=S.ev[idx];
  u64 Nu0=adj[u][0],Nu1=adj[u][1],Nv0=adj[v][0],Nv1=adj[v][1],bu=BIT(u),bv=BIT(v);
  adj[u][WI(v)]&=~bv;adj[v][WI(u)]&=~bu;
  u64 s0=Nu0,s1=Nu1;
  while(s0){int a=__builtin_ctzll(s0);s0&=s0-1;if(a==v)continue;cns[a][WI(v)]&=~bv;}
  while(s1){int a=64+__builtin_ctzll(s1);s1&=s1-1;if(a==v)continue;cns[a][WI(v)]&=~bv;}
  cns[v][0]&=~Nu0;cns[v][1]&=~Nu1;
  s0=Nv0;s1=Nv1;
  while(s0){int b=__builtin_ctzll(s0);s0&=s0-1;if(b==u)continue;cns[b][WI(u)]&=~bu;}
  while(s1){int b=64+__builtin_ctzll(s1);s1&=s1-1;if(b==u)continue;cns[b][WI(u)]&=~bu;}
  cns[u][0]&=~Nv0;cns[u][1]&=~Nv1;
  S.deg[u]--;S.deg[v]--;
  S.m--;
  int lu=S.eu[S.m],lv=S.ev[S.m];
  S.eu[idx]=lu;S.ev[idx]=lv;S.epos[lu][lv]=S.epos[lv][lu]=idx;
}
static void clearall(void){memset(&S,0,sizeof(S));memset(S.epos,0xff,sizeof(S.epos));S.m=0;}
static int pu[3000],pv[3000],npairs,SPLIT=0;
static void initpairs(void){npairs=0;for(int u=0;u<N;u++)for(int v=u+1;v<N;v++){if(SPLIT>0 && ((u<SPLIT)==(v<SPLIT))) continue;pu[npairs]=u;pv[npairs]=v;npairs++;}}
static void shufflepairs(void){for(int i=npairs-1;i>0;i--){int j=rnd()%(i+1);int t=pu[i];pu[i]=pu[j];pu[j]=t;t=pv[i];pv[i]=pv[j];pv[j]=t;}}
static void fill(void){int again=1;while(again){again=0;shufflepairs();for(int i=0;i<npairs;i++){int u=pu[i],v=pv[i];if(can_add(u,v)){add(u,v);again=1;}}}}
static int best=0;
static void save(const char*p){FILE*f=fopen(p,"w");for(int i=0;i<S.m;i++)fprintf(f,"%d %d\n",S.eu[i],S.ev[i]);fclose(f);}
int main(int argc,char**argv){
  double tlim=argc>1?atof(argv[1]):10.0;
  if(argc>2) rs=(unsigned long long)atoll(argv[2])*2654435761ULL+12345;
  const char*out=argc>3?argv[3]:"/work/best4.txt";
  if(argc>4) SPLIT=atoi(argv[4]);
  initpairs();
  clock_t t0=clock();
  clearall();
  if(argc>5){
    FILE*f=fopen(argv[5],"r"); int a,b;
    while(fscanf(f,"%d %d",&a,&b)==2){ if(!has(adj[a],b)) add(a,b); }
    fclose(f);
  }
  fill();
  memcpy(&C,&S,sizeof(State)); best=S.m; save(out);
  long long it=0;
  int curm=S.m;
  while(1){
    if(((double)(clock()-t0))/CLOCKS_PER_SEC>tlim) break;
    it++;
    // restore current
    memcpy(&S,&C,sizeof(State));
    int k=2+(int)(rnd()%12);
    if(S.m<=k) k=S.m-1;
    // removal: mix of uniform and clustered
    if(rnd()%2){
      for(int j=0;j<k;j++) remidx(rnd()%S.m);
    } else {
      int v=rnd()%N;
      int guard=0;
      while(k>0 && guard<200){
        guard++;
        // pick a random edge incident to v or random
        if(S.deg[v]>0){
          int idx=-1;
          for(int i=0;i<S.m;i++) if(S.eu[i]==v||S.ev[i]==v){ idx=i; break; }
          if(idx>=0){ remidx(idx); k--; }
          else v=rnd()%N;
        } else v=rnd()%N;
      }
      while(k>0 && S.m>1){ remidx(rnd()%S.m); k--; }
    }
    fill();
    int nm=S.m;
    if(nm>best){ best=nm; save(out); memcpy(&B,&S,sizeof(State)); fprintf(stderr,"it %lld best %d\n",it,best); fflush(stderr);}
    if(nm>=curm){ memcpy(&C,&S,sizeof(State)); curm=nm; }
    else if(rnd()%100<5){ memcpy(&C,&S,sizeof(State)); curm=nm; }
  }
  fprintf(stderr,"done best=%d iters=%lld\n",best,it);
  return 0;
}
