#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
typedef unsigned __int128 bs;
#define N 77
bs adj[N];
int ne;

static inline int pc(bs x){return __builtin_popcountll((unsigned long long)x)+__builtin_popcountll((unsigned long long)(x>>64));}
#define FOREACH(bsv, var) for(int _w=0;_w<2;_w++) for(unsigned long long _m=(unsigned long long)((bsv)>>(64*_w)); _m; _m&=_m-1) { int var=64*_w+__builtin_ctzll(_m);

static inline int addable(int u,int v){
  bs A=adj[u], B=adj[v];
  for(int w=0;w<2;w++){ unsigned long long m=(unsigned long long)(A>>(64*w));
    while(m){ int x=64*w+__builtin_ctzll(m); m&=m-1;
      bs Nx=adj[x];
      if(Nx&B) return 0;
      bs T=Nx&~((bs)1<<u);
      for(int w2=0;w2<2;w2++){ unsigned long long m2=(unsigned long long)(T>>(64*w2));
        while(m2){ int y=64*w2+__builtin_ctzll(m2); m2&=m2-1;
          if((adj[y]&B&~((bs)1<<x))!=0) return 0; } }
    } }
  return 1;
}
static inline void add_edge(int u,int v){ adj[u]|=((bs)1<<v); adj[v]|=((bs)1<<u); ne++; }
static inline void del_edge(int u,int v){ adj[u]&=~((bs)1<<v); adj[v]&=~((bs)1<<u); ne--; }

void collect_edges(int *eu,int *ev,int *cnt){
  int c=0;
  for(int i=0;i<N;i++){ bs m=adj[i] & ~((((bs)1)<<(i+1))-1);
    for(int w=0;w<2;w++){ unsigned long long mm=(unsigned long long)(m>>(64*w)); while(mm){int j=64*w+__builtin_ctzll(mm); mm&=mm-1; eu[c]=i; ev[c]=j; c++;} }
  }
  *cnt=c;
}
bs best[N]; int bestne=0;
void save_best(const char*fn){
  FILE*f=fopen(fn,"w");
  int eu[3000],ev[3000],c; collect_edges(eu,ev,&c);
  for(int i=0;i<c;i++) fprintf(f,"%d %d\n",eu[i],ev[i]);
  fclose(f);
}
double now(){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }
int pairs[N*N/2+10][2];
int npairs;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }

int main(int argc,char**argv){
  double tl=atof(argv[1]); const char*fn=argv[2];
  if(argc>3) rs=strtoull(argv[3],0,10);
  npairs=0;
  for(int i=0;i<N;i++) for(int j=i+1;j<N;j++){ pairs[npairs][0]=i; pairs[npairs][1]=j; npairs++; }
  double t0=now();
  int eu[3000],ev[3000],c;
  long iters=0;
  while(now()-t0<tl){
    iters++;
    /* build start */
    memset(adj,0,sizeof(adj)); ne=0;
    if(bestne>0 && (rnd()%100)<85){
      memcpy(adj,best,sizeof(best)); ne=bestne;
      int R=1+(rnd()%6); if(rnd()%20==0) R=10+rnd()%15;
      for(int k=0;k<R;k++){ collect_edges(eu,ev,&c); if(c==0)break; int r=rnd()%c; del_edge(eu[r],ev[r]); }
    }
    /* greedy fill */
    int changed=1;
    while(changed){ changed=0;
      /* random permutation */
      for(int i=npairs-1;i>0;i--){ int r=rnd()%(i+1); int a=pairs[i][0],b=pairs[i][1]; pairs[i][0]=pairs[r][0];pairs[i][1]=pairs[r][1]; pairs[r][0]=a;pairs[r][1]=b; }
      for(int i=0;i<npairs;i++){ int u=pairs[i][0],v=pairs[i][1];
        if((adj[u]>>v)&1) continue;
        if(addable(u,v)){ add_edge(u,v); changed=1; }
      }
    }
    if(ne>bestne){ bestne=ne; memcpy(best,adj,sizeof(adj)); save_best(fn); fprintf(stderr,"%d edges at iter %ld t=%.1f\n",bestne,iters,now()-t0); }
  }
  save_best(fn);
  fprintf(stderr,"iters=%ld best=%d\n",iters,bestne);
  printf("SCORE %d\n",bestne);
  return 0;
}
