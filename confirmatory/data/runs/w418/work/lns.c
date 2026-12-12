#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define N 504
#define W 8
static int X=7,Y=8,Z=9;
static uint64_t adjm[N][W];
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
static uint64_t used[W], one[W];
static int bestlen=0; static int bestpath[N];
static int lo,hi;
static double RANDP=0.15; static int SCOREMODE=0; static int BIDIR=1;
static clock_t t0; static double tlimit=10;

static inline void addv(int v){
  used[v>>6]|=1ULL<<(v&63);
  for(int k=0;k<6;k++){int u=nbr[v][k]; cnt[u]++; if(cnt[u]==1) sb(one,u); else cb(one,u);}
}
static inline void remv(int v){
  used[v>>6]&=~(1ULL<<(v&63));
  for(int k=0;k<6;k++){int u=nbr[v][k]; cnt[u]--; if(cnt[u]==1) sb(one,u); else cb(one,u);}
}
static inline void reset_state(){
  memset(cnt,0,sizeof cnt); memset(used,0,sizeof used); memset(one,0,sizeof one);
}
/* grow greedily (randomized) from both endpoints; returns length */
static int grow(){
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
    uint64_t *c=end?c2:c1;
    int cand[8],nc=0;
    for(int w=0;w<W;w++){ uint64_t x=c[w]; while(x){int b=__builtin_ctzll(x); x&=x-1; cand[nc++]=w*64+b;} }
    int pick;
    if(nc==1) pick=cand[0];
    else if(rndd()<RANDP) pick=cand[rndint(nc)];
    else{
      int bs=-1000,bl[8],nb=0;
      for(int i=0;i<nc;i++){ int cd=cand[i]; int s=0;
        for(int k=0;k<6;k++){int u=nbr[cd][k]; if(cnt[u]==0) s++;}
        if(SCOREMODE==1) s=-s;
        if(s>bs){bs=s;nb=0;bl[nb++]=cd;} else if(s==bs&&nb<8) bl[nb++]=cd;
      }
      pick=bl[rndint(nb)];
    }
    addv(pick);
    if(end) path[++hi]=pick; else path[--lo]=pick;
  }
  return hi-lo+1;
}

int main(int argc,char**argv){
  rngstate=argc>1?strtoull(argv[1],0,10):12345;
  tlimit=argc>2?atof(argv[2]):10.0;
  RANDP=argc>3?atof(argv[3]):0.15;
  SCOREMODE=argc>4?atoi(argv[4]):0;
  BIDIR=argc>5?atoi(argv[5]):1;
  if(!rngstate) rngstate=88172645463325252ULL;
  for(int x=0;x<X;x++)for(int y=0;y<Y;y++)for(int z=0;z<Z;z++){
    int v=vid(x,y,z);
    int nx[6]={ (x+1)%X,(x+X-1)%X,x,x,x,x };
    int ny[6]={ y,y,(y+1)%Y,(y+Y-1)%Y,y,y };
    int nz[6]={ z,z,z,z,(z+1)%Z,(z+Z-1)%Z };
    for(int k=0;k<6;k++){int u=vid(nx[k],ny[k],nz[k]); nbr[v][k]=u; adjm[v][u>>6]|=1ULL<<(u&63);}
  }
  t0=clock();
  /* initial: random restarts */
  int cur=0; int curpath[N];
  reset_state(); lo=hi=N; int s=rndint(N); path[N]=s; addv(s); cur=grow();
  memcpy(curpath,path+lo,cur*sizeof(int));
  bestlen=cur; memcpy(bestpath,curpath,cur*sizeof(int));
  long iters=0, acc=0;
  while(1){
    iters++;
    if((iters&1023)==0 && ((double)(clock()-t0)/CLOCKS_PER_SEC)>tlimit) break;
    /* choose cut length */
    int k;
    if(rndd()<0.02){ /* full restart */
      reset_state(); lo=hi=N; int st=rndint(N); path[N]=st; addv(st);
      cur=grow(); memcpy(curpath,path+lo,cur*sizeof(int));
    } else {
      int cutfrom = rnd()&1; /* cut tail at hi or lo */
      int len=cur;
      int minlen = (int)(len*(0.4+0.5*rndd()));
      if(minlen<2) minlen=2;
      k = minlen + rndint(len-minlen+1);
      if(k>len) k=len;
      /* restore state to current path then truncate */
      reset_state(); lo=hi=N; path[N]=curpath[0]; addv(curpath[0]);
      for(int i=1;i<k;i++){ path[++hi]=curpath[i]; addv(curpath[i]); }
      cur=grow();
      if(cur>=len){ memcpy(curpath,path+lo,cur*sizeof(int)); acc++; }
      else { /* revert: restore state to curpath */
        reset_state(); lo=hi=N; path[N]=curpath[0]; addv(curpath[0]);
        for(int i=1;i<len;i++){ path[++hi]=curpath[i]; addv(curpath[i]); }
        cur=len;
      }
    }
    if(cur>bestlen){ bestlen=cur; memcpy(bestpath,curpath,cur*sizeof(int));
      printf("t=%.2f best=%d iters=%ld\n",(double)(clock()-t0)/CLOCKS_PER_SEC,bestlen,iters); fflush(stdout);}
  }
  printf("FINAL best=%d iters=%ld acc=%ld\n",bestlen,iters,acc);
  FILE*f=fopen(argv[6]?argv[6]:"/tmp/lns.txt","w");
  for(int i=0;i<bestlen;i++){int v=bestpath[i]; int x=v/(Y*Z), r=v%(Y*Z), y=r/Z, z=r%Z; fprintf(f,"%d %d %d\n",x,y,z);}
  fclose(f);
  return 0;
}
