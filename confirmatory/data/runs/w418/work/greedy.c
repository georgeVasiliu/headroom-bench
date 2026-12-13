#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define N 504
#define W 8
static int X=7,Y=8,Z=9;
static uint64_t adjm[N][W];
static uint64_t fullmask[W];
static int nbr[N][6];
static inline int vid(int x,int y,int z){return (x*Y+y)*Z+z;}
static inline int pc(uint64_t x){return __builtin_popcountll(x);}
static inline void sb(uint64_t*a,int i){a[i>>6]|=1ULL<<(i&63);}
static inline void cb(uint64_t*a,int i){a[i>>6]&=~(1ULL<<(i&63));}

static unsigned long long rngstate;
static inline unsigned long long rnd(){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate; }
static inline int rndint(int n){ return (int)(rnd()%(unsigned long long)n); }
static inline double rndd(){ return (rnd()>>11)*(1.0/9007199254740992.0); }

static int path[2*N];
static unsigned char cnt[N];
static uint64_t used[W], one[W]; /* one: cnt==1 mask */
static int bestlen=0; static int bestpath[N];
static int SCOREMODE=0; static double RANDP=0.0; static int BIDIR=1;

static inline void addv(int v){
  used[v>>6]|=1ULL<<(v&63);
  for(int k=0;k<6;k++){int u=nbr[v][k]; cnt[u]++; if(cnt[u]==1) sb(one,u); else cb(one,u);}
}
static inline void remv(int v){
  used[v>>6]&=~(1ULL<<(v&63));
  for(int k=0;k<6;k++){int u=nbr[v][k]; cnt[u]--; if(cnt[u]==1) sb(one,u); else cb(one,u);}
}

static int run(int start){
  int lo=N,hi=N;
  memset(cnt,0,sizeof cnt); memset(used,0,sizeof used); memset(one,0,sizeof one);
  path[N]=start; addv(start);
  while(1){
    int e1=path[lo], e2=path[hi];
    uint64_t c1[W],c2[W]; int n1=0,n2=0;
    for(int w=0;w<W;w++){c1[w]=adjm[e1][w]&one[w]&~used[w]; n1+=pc(c1[w]);}
    int end;
    if(lo==hi){ if(n1==0) break; end=0; }
    else if(BIDIR){
      for(int w=0;w<W;w++){c2[w]=adjm[e2][w]&one[w]&~used[w]; n2+=pc(c2[w]);}
      if(n1==0&&n2==0) break;
      if(n1==0) end=1; else if(n2==0) end=0; else end=(n1<n2)?0:((n2<n1)?1:(rnd()&1));
    } else { if(n1==0) break; end=0; }
    uint64_t *c = end?c2:c1;
    int cand[8],nc=0;
    for(int w=0;w<W;w++){ uint64_t x=c[w]; while(x){int b=__builtin_ctzll(x); x&=x-1; cand[nc++]=w*64+b;} }
    int pick;
    if(nc==1) pick=cand[0];
    else if(RANDP>0 && rndd()<RANDP) pick=cand[rndint(nc)];
    else {
      int bs=-1000000; int bl[8]; int nb=0;
      for(int i=0;i<nc;i++){
        int cd=cand[i]; int sc=0;
        /* free neighbours of cd after adding: neighbours u with cnt==1 (only cd) */
        for(int k=0;k<6;k++){int u=nbr[cd][k]; if(cnt[u]==0 && !(used[u>>6]>>(u&63)&1)) sc++;}
        if(SCOREMODE==1) sc=-sc;
        if(sc>bs){bs=sc;nb=0;bl[nb++]=cd;}
        else if(sc==bs && nb<8) bl[nb++]=cd;
      }
      pick=bl[rndint(nb)];
    }
    addv(pick);
    if(end) path[++hi]=pick; else path[--lo]=pick;
  }
  int len=hi-lo+1;
  if(len>bestlen){bestlen=len; memcpy(bestpath,path+lo,len*sizeof(int));}
  return len;
}

int main(int argc,char**argv){
  rngstate=argc>1?strtoull(argv[1],0,10):12345;
  long iters=argc>2?atol(argv[2]):10000;
  SCOREMODE=argc>3?atoi(argv[3]):0;
  RANDP=argc>4?atof(argv[4]):0.0;
  BIDIR=argc>5?atoi(argv[5]):1;
  if(!rngstate) rngstate=88172645463325252ULL;
  for(int i=0;i<W;i++) fullmask[i]=~0ULL;
  for(int x=0;x<X;x++)for(int y=0;y<Y;y++)for(int z=0;z<Z;z++){
    int v=vid(x,y,z);
    int nx[6]={ (x+1)%X,(x+X-1)%X,x,x,x,x };
    int ny[6]={ y,y,(y+1)%Y,(y+Y-1)%Y,y,y };
    int nz[6]={ z,z,z,z,(z+1)%Z,(z+Z-1)%Z };
    for(int k=0;k<6;k++){int u=vid(nx[k],ny[k],nz[k]); nbr[v][k]=u; adjm[v][u>>6]|=1ULL<<(u&63);}
  }
  long sum=0;
  for(long i=0;i<iters;i++){ int s=rndint(N); sum+=run(s); }
  printf("best=%d mean=%.2f\n",bestlen,(double)sum/iters);
  if(argc>6){
    FILE*f=fopen(argv[6],"w");
    for(int i=0;i<bestlen;i++){int v=bestpath[i]; int x=v/(Y*Z), r=v%(Y*Z), y=r/Z, z=r%Z; fprintf(f,"%d %d %d\n",x,y,z);}
    fclose(f);
  }
  return 0;
}
