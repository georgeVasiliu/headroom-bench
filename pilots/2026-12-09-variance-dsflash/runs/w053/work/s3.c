#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#define N 77
#define W 2
typedef uint64_t u64;
static u64 adj[N][W], cns[N][W];
static int deg[N], eu[2048], ev[2048], epos[N][N], m;
static unsigned long long rs=88172645463325252ULL;
static inline u64 rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
#define BIT(i) (1ULL<<((i)&63))
#define WI(i) ((i)>>6)
static inline int has(const u64*s,int i){ return (s[WI(i)]>>((i)&63))&1; }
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
  adj[u][WI(v)]|=bv;adj[v][WI(u)]|=bu;deg[u]++;deg[v]++;
  eu[m]=u;ev[m]=v;epos[u][v]=epos[v][u]=m;m++;
}
static void clearall(void){memset(adj,0,sizeof(adj));memset(cns,0,sizeof(cns));memset(deg,0,sizeof(deg));memset(epos,0xff,sizeof(epos));m=0;}
static int pu[3000],pv[3000],npairs;
static void initpairs(void){npairs=0;for(int u=0;u<N;u++)for(int v=u+1;v<N;v++){pu[npairs]=u;pv[npairs]=v;npairs++;}}
static int bestcap[12];
int main(int argc,char**argv){
  double tlim=argc>1?atof(argv[1]):5.0;
  if(argc>2) rs=(unsigned long long)atoll(argv[2])*2654435761ULL+12345;
  initpairs();
  clock_t t0=clock();
  int cap=3;
  long long rounds=0;
  while(((double)(clock()-t0))/CLOCKS_PER_SEC < tlim){
    cap = 4 + (int)(rounds%7); // cycle caps 4..10
    clearall();
    int again=1;
    while(again){
      again=0;
      for(int i=npairs-1;i>0;i--){int j=rnd()%(i+1);int t=pu[i];pu[i]=pu[j];pu[j]=t;t=pv[i];pv[i]=pv[j];pv[j]=t;}
      for(int i=0;i<npairs;i++){int u=pu[i],v=pv[i];
        if(deg[u]>=cap||deg[v]>=cap) continue;
        if(can_add(u,v)){add(u,v);again=1;}
      }
    }
    if(m>bestcap[cap]){bestcap[cap]=m;
      char nm[64]; sprintf(nm,"/work/cap%d.txt",cap); FILE*f=fopen(nm,"w");
      for(int i=0;i<m;i++)fprintf(f,"%d %d\n",eu[i],ev[i]); fclose(f);
    }
    rounds++;
  }
  for(int c=4;c<=10;c++) printf("cap %d best %d\n",c,bestcap[c]);
  printf("rounds %lld\n",rounds);
  return 0;
}
