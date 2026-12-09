#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define N 77
typedef unsigned __int128 u128;
static u128 adj[N];
static int deg[N];
static int curE;

static uint64_t rng_state=88172645463325252ULL;
static inline uint64_t xr(void){ rng_state^=rng_state<<13; rng_state^=rng_state>>7; rng_state^=rng_state<<17; return rng_state; }
static inline int rnd(int n){ return (int)(xr()%(uint64_t)n); }

static inline int ctz128(u128 x){ uint64_t lo=(uint64_t)x; if(lo) return __builtin_ctzll(lo); uint64_t hi=(uint64_t)(x>>64); return 64+__builtin_ctzll(hi); }
static inline int has(int u,int v){ return (int)((adj[u]>>v)&1); }
static inline void addE(int u,int v){ adj[u]|=((u128)1<<v); adj[v]|=((u128)1<<u); deg[u]++; deg[v]++; curE++; }
static inline void delE(int u,int v){ adj[u]&=~((u128)1<<v); adj[v]&=~((u128)1<<u); deg[u]--; deg[v]--; curE--; }

static int pairs_u[3000],pairs_v[3000],npairs;

static inline int safe(int u,int v){
  if(has(u,v)) return 0;
  u128 Nu=adj[u], Nv=adj[v], m;
  m=Nu;
  while(m){ int x=ctz128(m); m&=m-1;
    if(adj[x]&Nv&~((u128)1<<x)) return 0;
  }
  m=Nu;
  while(m){ int x=ctz128(m); m&=m-1;
    u128 my=adj[x]&~((u128)1<<u)&~((u128)1<<v);
    while(my){ int y=ctz128(my); my&=my-1;
      if(adj[y]&Nv&~((u128)1<<x)) return 0;
    }
  }
  return 1;
}

static void greedy_add(void){
  int changed=1;
  while(changed){
    changed=0;
    for(int i=0;i<npairs;i++){ int t=rnd(npairs); int a=pairs_u[t],b=pairs_v[t];
      if(!has(a,b)&&safe(a,b)){ addE(a,b); changed=1; } }
  }
}

static u128 bestAdj[N]; static int bestE=-1;

static void save_best(void){
  FILE*f=fopen("/work/s/best.txt","w");
  for(int u=0;u<N;u++) for(int v=u+1;v<N;v++) if((bestAdj[u]>>v)&1) fprintf(f,"%d %d\n",u,v);
  fclose(f);
}

int main(int argc,char**argv){
  double tlim = argc>1?atof(argv[1]):20.0;
  if(argc>2) rng_state = (uint64_t)atoll(argv[2])*2654435761ULL+12345;
  npairs=0;
  for(int u=0;u<N;u++) for(int v=u+1;v<N;v++){ pairs_u[npairs]=u; pairs_v[npairs]=v; npairs++; }
  clock_t t0=clock();
  long iters=0;
  while(1){
    // fresh start
    memset(adj,0,sizeof(adj)); memset(deg,0,sizeof(deg)); curE=0;
    greedy_add();
    int curB=curE;
    // ILS
    int stall=0;
    while(stall<3000){
      // kick
      int k=1+rnd(3);
      int savedu[8],savedv[8],ns=0;
      for(int i=0;i<k;i++){
        if(curE==0) break;
        // pick random edge
        int tries=0,uu,vv,ok=0;
        while(tries++<200){ int a=rnd(N),b=rnd(N); if(a==b) continue; if(a>b){int t=a;a=b;b=t;} if(has(a,b)){uu=a;vv=b;ok=1;break;} }
        if(!ok) break;
        delE(uu,vv); savedu[ns]=uu; savedv[ns]=vv; ns++;
      }
      greedy_add();
      if(curE>curB){ curB=curE; stall=0; } else stall++;
      if(curE>bestE){ bestE=curE; memcpy(bestAdj,adj,sizeof(adj)); save_best(); fprintf(stderr,"best %d iters %ld time %.1f\n",bestE,iters,((double)(clock()-t0))/CLOCKS_PER_SEC); }
      iters++;
      if(((double)(clock()-t0))/CLOCKS_PER_SEC>tlim) goto done;
    }
    if(((double)(clock()-t0))/CLOCKS_PER_SEC>tlim) break;
  }
 done:
  printf("BEST %d\n",bestE);
  return 0;
}
