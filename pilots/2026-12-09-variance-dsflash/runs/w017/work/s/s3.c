#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define N 77
typedef unsigned __int128 u128;
static u128 adj[N], snap[N];
static int curE, snapE;
static uint64_t rs=88172645463325252ULL;
static inline uint64_t xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int n){ return (int)(xr()%(uint64_t)n); }
static inline int ctz128(u128 x){ uint64_t lo=(uint64_t)x; if(lo) return __builtin_ctzll(lo); return 64+__builtin_ctzll((uint64_t)(x>>64)); }
static inline int has(int u,int v){ return (int)((adj[u]>>v)&1); }
static inline void addE(int u,int v){ adj[u]|=((u128)1<<v); adj[v]|=((u128)1<<u); curE++; }
static inline void delE(int u,int v){ adj[u]&=~((u128)1<<v); adj[v]&=~((u128)1<<u); curE--; }

static int pu[3000],pv[3000],np;

// returns 1 if adding u-v is safe
static inline int safe(int u,int v){
  u128 m,Nu=adj[u],Nv=adj[v];
  m=Nu;
  while(m){ int x=ctz128(m); m&=m-1;
    if(adj[x]&Nv&~((u128)1<<x)) return 0; }
  m=Nu;
  while(m){ int x=ctz128(m); m&=m-1;
    u128 my=adj[x]&~((u128)1<<u)&~((u128)1<<v);
    while(my){ int y=ctz128(my); my&=my-1;
      if(adj[y]&Nv&~((u128)1<<x)) return 0; } }
  return 1;
}

static int fill(void){
  int added=0,changed=1;
  while(changed){ changed=0;
    for(int i=0;i<np;i++){ int t=rnd(np); int a=pu[t],b=pv[t];
      if(!has(a,b)&&safe(a,b)){ addE(a,b); changed=1; added++; } } }
  return added;
}

static u128 bestAdj[N]; static int bestE=-1;
static void save_best(void){
  FILE*f=fopen("/work/s/best3.txt","w");
  for(int u=0;u<N;u++) for(int v=u+1;v<N;v++) if((bestAdj[u]>>v)&1) fprintf(f,"%d %d\n",u,v);
  fclose(f);
}

// get list of edges
static int elist_u[4000],elist_v[4000],ne;
static void get_edges(void){ ne=0; for(int u=0;u<N;u++){ u128 m=adj[u]; while(m){ int v=ctz128(m); m&=m-1; if(v>u){ elist_u[ne]=u; elist_v[ne]=v; ne++; } } } }

int main(int argc,char**argv){
  double tlim=argc>1?atof(argv[1]):20.0;
  if(argc>2) rs=(uint64_t)atoll(argv[2])*2654435761ULL+12345;
  np=0; for(int u=0;u<N;u++) for(int v=u+1;v<N;v++){ pu[np]=u; pv[np]=v; np++; }
  clock_t t0=clock();
  memset(adj,0,sizeof(adj)); curE=0; fill();
  bestE=curE; memcpy(bestAdj,adj,sizeof(adj)); save_best();
  fprintf(stderr,"init %d\n",curE);
  int rounds=0;
  while(1){
    // local search sweep
    int improved=1;
    while(improved){
      improved=0;
      get_edges();
      for(int i=ne-1;i>0;i--){ int j=rnd(i+1); int t=elist_u[i];elist_u[i]=elist_u[j];elist_u[j]=t; t=elist_v[i];elist_v[i]=elist_v[j];elist_v[j]=t; }
      for(int i=0;i<ne;i++){
        int a=elist_u[i],b=elist_v[i];
        if(!has(a,b)) continue;
        memcpy(snap,adj,sizeof(adj)); snapE=curE;
        delE(a,b);
        fill();
        if(curE>snapE){ improved=1;
          if(curE>bestE){ bestE=curE; memcpy(bestAdj,adj,sizeof(adj)); save_best();
            fprintf(stderr,"best %d t %.1f\n",bestE,((double)(clock()-t0))/CLOCKS_PER_SEC); } }
        else { memcpy(adj,snap,sizeof(adj)); curE=snapE; }
        if(((double)(clock()-t0))/CLOCKS_PER_SEC>tlim) goto done;
      }
    }
    // perturb
    rounds++;
    memcpy(adj,bestAdj,sizeof(adj)); curE=bestE;
    int k=2+rnd(3);
    for(int i=0;i<k;i++){ get_edges(); if(ne==0)break; int j=rnd(ne); delE(elist_u[j],elist_v[j]); }
    fill();
    if(curE>bestE){ bestE=curE; memcpy(bestAdj,adj,sizeof(adj)); save_best(); fprintf(stderr,"best %d (perturb) t %.1f\n",bestE,((double)(clock()-t0))/CLOCKS_PER_SEC); }
  }
 done:
  printf("BEST %d rounds %d\n",bestE,rounds);
  return 0;
}
