#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N 504

static int nb[N][6];
static int in[N], cnt[N], path[N], L;
static int best[N], bestlen;
static unsigned long long rs;
static double tlimit;
static struct timespec t0;
static int policy;

static inline unsigned rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>16); }
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return (t.tv_sec-t0.tv_sec)+1e-9*(t.tv_nsec-t0.tv_nsec); }

static inline int idx(int x,int y,int z){ return (x*NY+y)*NZ+z; }

static void build(void){
  int x,y,z,k=0;
  for(x=0;x<NX;x++)for(y=0;y<NY;y++)for(z=0;z<NZ;z++){
    int v=idx(x,y,z),m=0;
    nb[v][m++]=idx((x+1)%NX,y,z);
    nb[v][m++]=idx((x+NX-1)%NX,y,z);
    nb[v][m++]=idx(x,(y+1)%NY,z);
    nb[v][m++]=idx(x,(y+NY-1)%NY,z);
    nb[v][m++]=idx(x,y,(z+1)%NZ);
    nb[v][m++]=idx(x,y,(z+NZ-1)%NZ);
  }
}

static inline void addv(int w){
  in[w]=1;
  for(int i=0;i<6;i++) cnt[nb[w][i]]++;
  path[L++]=w;
}
static inline void remv(void){
  int w=path[--L];
  in[w]=0;
  for(int i=0;i<6;i++) cnt[nb[w][i]]--;
}

static void savebest(void){
  FILE*f=fopen("/work/best.txt","w");
  for(int i=0;i<bestlen;i++){
    int v=best[i];
    int x=v/(NY*NZ), r=v%(NY*NZ), y=r/NZ, z=r%NZ;
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
}

/* count onward options for candidate w (not yet added) */
static inline int onward(int w){
  int c=0;
  for(int i=0;i<6;i++){ int v=nb[w][i]; if(!in[v] && cnt[v]==0) c++; }
  return c;
}

static void grow(void){
  while(1){
    int u=path[L-1];
    int cand[6], nc=0;
    for(int i=0;i<6;i++){ int w=nb[u][i]; if(!in[w] && cnt[w]==1) cand[nc++]=w; }
    if(!nc) return;
    int pick;
    if(policy==0){ pick=cand[rnd()%nc]; }
    else if(policy==1){ /* warnsdorff min */
      int bv=99,bi=0,ties=0;
      for(int i=0;i<nc;i++){ int o=onward(cand[i]); if(o<bv){bv=o;bi=i;ties=1;} else if(o==bv){ties++; if(rnd()%ties==0) bi=i;} }
      pick=cand[bi];
    } else if(policy==2){ /* max onward */
      int bv=-1,bi=0,ties=0;
      for(int i=0;i<nc;i++){ int o=onward(cand[i]); if(o>bv){bv=o;bi=i;ties=1;} else if(o==bv){ties++; if(rnd()%ties==0) bi=i;} }
      pick=cand[bi];
    } else { /* random with prob of warnsdorff */
      if(rnd()%4){ int bv=99,bi=0,ties=0;
        for(int i=0;i<nc;i++){ int o=onward(cand[i]); if(o<bv){bv=o;bi=i;ties=1;} else if(o==bv){ties++; if(rnd()%ties==0) bi=i;} }
        pick=cand[bi]; }
      else pick=cand[rnd()%nc];
    }
    addv(pick);
  }
}

static void reset(void){ memset(in,0,sizeof(in)); memset(cnt,0,sizeof(cnt)); L=0; }

int main(int argc,char**argv){
  unsigned seed = argc>1? (unsigned)strtoul(argv[1],0,10):12345;
  tlimit = argc>2? atof(argv[2]):10.0;
  policy = argc>3? atoi(argv[3]):0;
  int KMAX = argc>4? atoi(argv[4]):6;
  rs = seed*2654435761ULL+88172645463325252ULL; if(!rs) rs=1;
  build();
  bestlen=0;
  clock_gettime(CLOCK_MONOTONIC,&t0);
  int cur[N], curlen=0;
  long long iters=0, restarts=0;
  while(now()<tlimit){
    /* fresh greedy from random start */
    reset();
    addv(rnd()%N);
    grow();
    if(L>bestlen){ bestlen=L; memcpy(best,path,sizeof(int)*L); savebest(); }
    curlen=L; memcpy(cur,path,sizeof(int)*L);
    restarts++;
    /* ILS on this chain */
    int stall=0;
    while(stall<2000 && now()<tlimit){
      /* restore cur */
      reset();
      for(int i=0;i<curlen;i++) addv(cur[i]);
      int k = 1 + (int)(rnd()%(unsigned)KMAX);
      if(k>curlen) k=curlen;
      for(int i=0;i<k;i++) remv();
      grow();
      iters++;
      if(L>=curlen){
        if(L>curlen) stall=0; else stall++;
        curlen=L; memcpy(cur,path,sizeof(int)*L);
        if(L>bestlen){ bestlen=L; memcpy(best,path,sizeof(int)*L); savebest();
          fprintf(stderr,"%.2f new best %d (iters %lld restarts %lld)\n",now(),bestlen,iters,restarts); }
      } else stall++;
    }
  }
  fprintf(stderr,"final best %d iters %lld restarts %lld\n",bestlen,iters,restarts);
  savebest();
  return 0;
}
