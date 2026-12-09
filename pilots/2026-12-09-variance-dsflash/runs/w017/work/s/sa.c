#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <time.h>

#define N 77
typedef unsigned __int128 u128;
static u128 adj[N];
static int curE, curC;
static uint64_t rs=88172645463325252ULL;
static inline uint64_t xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int n){ return (int)(xr()%(uint64_t)n); }
static inline double rndd(void){ return (xr()>>11)*(1.0/9007199254740992.0); }
static inline int ctz128(u128 x){ uint64_t lo=(uint64_t)x; if(lo) return __builtin_ctzll(lo); return 64+__builtin_ctzll((uint64_t)(x>>64)); }
static inline int popc128(u128 x){ return __builtin_popcountll((uint64_t)x)+__builtin_popcountll((uint64_t)(x>>64)); }
static inline int has(int u,int v){ return (int)((adj[u]>>v)&1); }
static inline void addE(int u,int v){ adj[u]|=((u128)1<<v); adj[v]|=((u128)1<<u); curE++; }
static inline void delE(int u,int v){ adj[u]&=~((u128)1<<v); adj[v]&=~((u128)1<<u); curE--; }

static inline int cntpaths(int a,int b){
  u128 Na=adj[a], Nb=adj[b], m, bita=(u128)1<<a, bitb=(u128)1<<b;
  int c=0;
  m=Na&~bitb;
  while(m){ int x=ctz128(m); m&=m-1;
    c+=popc128(adj[x]&Nb&~((u128)1<<x)&~bita); }
  m=Na&~bitb;
  while(m){ int x=ctz128(m); m&=m-1;
    u128 my=adj[x]&~bita&~bitb;
    while(my){ int y=ctz128(my); my&=my-1;
      c+=popc128(adj[y]&Nb&~((u128)1<<x)&~bita); } }
  return c;
}

static int pu[3000],pv[3000],np;
static int safe(int u,int v){ return cntpaths(u,v)==0; }
static int fill(void){
  int added=0,changed=1;
  while(changed){ changed=0;
    for(int i=0;i<np;i++){ int t=rnd(np); int a=pu[t],b=pv[t];
      if(!has(a,b)&&cntpaths(a,b)==0){ addE(a,b); changed=1; added++; } } }
  return added;
}
static int recomputeC(void){
  int c=0;
  for(int u=0;u<N;u++){ u128 m=adj[u]; while(m){ int v=ctz128(m); m&=m-1; if(v>u) c+=cntpaths(u,v); } }
  return c;
}

static u128 bestAdj[N]; static int bestE=-1;
static void save_best(void){
  FILE*f=fopen("/work/s/bestsa.txt","w");
  for(int u=0;u<N;u++) for(int v=u+1;v<N;v++) if((bestAdj[u]>>v)&1) fprintf(f,"%d %d\n",u,v);
  fclose(f);
}

int main(int argc,char**argv){
  double tlim=argc>1?atof(argv[1]):20.0;
  if(argc>2) rs=(uint64_t)atoll(argv[2])*2654435761ULL+12345;
  np=0; for(int u=0;u<N;u++) for(int v=u+1;v<N;v++){ pu[np]=u; pv[np]=v; np++; }
  clock_t t0=clock();
  double lam=3.0;
  int round=0;
  while(1){
    round++;
    // init: greedy fill from scratch (or keep previous best if better)
    memset(adj,0,sizeof(adj)); curE=0;
    fill(); curC=0;
    if(curE>bestE){ bestE=curE; memcpy(bestAdj,adj,sizeof(adj)); save_best(); fprintf(stderr,"R%d init %d t %.1f\n",round,bestE,((double)(clock()-t0))/CLOCKS_PER_SEC); }
    double T0=1.2, T1=0.12;
    long long steps=0, maxsteps=1500000;
    double Tend=((double)(clock()-t0))/CLOCKS_PER_SEC + (tlim-((double)(clock()-t0))/CLOCKS_PER_SEC)*0.5;
    while(((double)(clock()-t0))/CLOCKS_PER_SEC < Tend && steps<maxsteps){
      steps++;
      double frac = ((double)(clock()-t0))/CLOCKS_PER_SEC/Tend; if(frac>1) frac=1;
      double T = T0*pow(T1/T0, frac);
      int a=rnd(N),b=rnd(N); if(a==b) continue;
      int p=cntpaths(a,b);
      double df;
      if(has(a,b)) df = 1.0 - lam*p; else df = lam*p - 1.0;
      int acc = (df<=0.0) || (rndd() < exp(-df/T));
      if(acc){
        if(has(a,b)){ delE(a,b); curC-=p; } else { addE(a,b); curC+=p; }
        if(curC==0 && curE>bestE){
          int add=fill();
          if(curC==0 && curE>bestE){ bestE=curE; memcpy(bestAdj,adj,sizeof(adj)); save_best();
            fprintf(stderr,"best %d t %.1f steps %lld\n",bestE,((double)(clock()-t0))/CLOCKS_PER_SEC,steps); }
          else if(add){ /* fill may have broken nothing; curC stays 0 */ }
        }
      }
    }
    fprintf(stderr,"round %d done E=%d C=%d t %.1f\n",round,curE,curC,((double)(clock()-t0))/CLOCKS_PER_SEC);
    if(((double)(clock()-t0))/CLOCKS_PER_SEC>tlim) break;
  }
  printf("BEST %d\n",bestE);
  return 0;
}
