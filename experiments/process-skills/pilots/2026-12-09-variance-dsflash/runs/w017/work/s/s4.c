#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#define N 77
typedef unsigned __int128 u128;
static u128 adj[N]; static int deg[N],curE;
static uint64_t rs=1234567ULL;
static inline uint64_t xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int n){ return (int)(xr()%(uint64_t)n); }
static inline int ctz128(u128 x){ uint64_t lo=(uint64_t)x; if(lo) return __builtin_ctzll(lo); return 64+__builtin_ctzll((uint64_t)(x>>64)); }
static inline int has(int u,int v){ return (int)((adj[u]>>v)&1); }
static inline void addE(int u,int v){ adj[u]|=((u128)1<<v); adj[v]|=((u128)1<<u); deg[u]++; deg[v]++; curE++; }
static inline void delE(int u,int v){ adj[u]&=~((u128)1<<v); adj[v]&=~((u128)1<<u); deg[u]--; deg[v]--; curE--; }
static int pu[3000],pv[3000],np,ord[3000];
static inline int safe(int u,int v){
  u128 m,Nu=adj[u],Nv=adj[v];
  m=Nu; while(m){ int x=ctz128(m); m&=m-1; if(adj[x]&Nv&~((u128)1<<x)) return 0; }
  m=Nu; while(m){ int x=ctz128(m); m&=m-1;
    u128 my=adj[x]&~((u128)1<<u)&~((u128)1<<v);
    while(my){ int y=ctz128(my); my&=my-1; if(adj[y]&Nv&~((u128)1<<x)) return 0; } }
  return 1;
}
static void order_ds(void){
  static int cnt[200],st[200]; int key[3000];
  memset(cnt,0,sizeof(cnt));
  for(int i=0;i<np;i++){ key[i]=deg[pu[i]]+deg[pv[i]]; cnt[key[i]]++; }
  int s=0; for(int k=0;k<200;k++){ st[k]=s; s+=cnt[k]; }
  for(int i=0;i<np;i++) ord[st[key[i]]++]=i;
}
static void fill_ds(void){
  int changed=1;
  while(changed){ changed=0; order_ds();
    for(int t=0;t<np;t++){ int i=ord[t],a=pu[i],b=pv[i];
      if(!has(a,b)&&safe(a,b)){ addE(a,b); changed=1; } } }
}
int main(int argc,char**argv){
  double tlim=argc>1?atof(argv[1]):5.0;
  if(argc>2) rs=(uint64_t)atoll(argv[2])*2654435761ULL+12345;
  np=0; for(int u=0;u<N;u++) for(int v=u+1;v<N;v++){ pu[np]=u;pv[np]=v;np++; }
  clock_t t0=clock(); int best=0; long rounds=0;
  while(((double)(clock()-t0))/CLOCKS_PER_SEC<tlim){
    memset(adj,0,sizeof(adj)); memset(deg,0,sizeof(deg)); curE=0;
    fill_ds(); rounds++;
    if(curE>best){ best=curE; fprintf(stderr,"ds-greedy best %d round %ld\n",best,rounds); }
  }
  printf("BEST %d rounds %ld\n",best,rounds);
  return 0;
}
