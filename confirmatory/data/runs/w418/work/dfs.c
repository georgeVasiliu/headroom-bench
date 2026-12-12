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
static double RANDP=0.2;
static long long nodes=0, nodeLimit=0;
static double tlimit=0; static clock_t t0;

static inline void addv(int v){
  used[v>>6]|=1ULL<<(v&63);
  for(int k=0;k<6;k++){int u=nbr[v][k]; cnt[u]++; if(cnt[u]==1) sb(one,u); else cb(one,u);}
}
static inline void remv(int v){
  used[v>>6]&=~(1ULL<<(v&63));
  for(int k=0;k<6;k++){int u=nbr[v][k]; cnt[u]--; if(cnt[u]==1) sb(one,u); else cb(one,u);}
}

static int lo,hi;

static void record(int len){
  if(len>bestlen){bestlen=len; memcpy(bestpath,path+lo,len*sizeof(int));}
}

static int candbuf[N][8]; static int candn[N]; /* per depth */
static int scorebuf[N][8];

static int dfs(int depth){
  nodes++;
  int len=hi-lo+1;
  if(len>bestlen){ record(len); }
  if(tlimit>0 && (nodes&255)==0 && ((double)(clock()-t0)/CLOCKS_PER_SEC)>tlimit) return 1;
  int e1=path[lo], e2=path[hi];
  uint64_t c1[W],c2[W]; int n1=0,n2=0;
  for(int w=0;w<W;w++){c1[w]=adjm[e1][w]&one[w]&~used[w]; n1+=pc(c1[w]);}
  int ends[2], ne=0;
  if(lo==hi){ if(n1) ends[ne++]=0; }
  else {
    for(int w=0;w<W;w++){c2[w]=adjm[e2][w]&one[w]&~used[w]; n2+=pc(c2[w]);}
    if(n1&&n2){ if(n1<n2){ends[ne++]=0;ends[ne++]=1;} else if(n2<n1){ends[ne++]=1;ends[ne++]=0;} else { if(rnd()&1){ends[ne++]=0;ends[ne++]=1;} else {ends[ne++]=1;ends[ne++]=0;} } }
    else if(n1) ends[ne++]=0;
    else if(n2) ends[ne++]=1;
  }
  for(int ei=0;ei<ne;ei++){
    int end=ends[ei];
    uint64_t *c = end?c2:c1;
    int *cand=candbuf[depth]; int nc=0;
    for(int w=0;w<W;w++){ uint64_t x=c[w]; while(x){int b=__builtin_ctzll(x); x&=x-1; cand[nc++]=w*64+b;} }
    int *sc=scorebuf[depth];
    for(int i=0;i<nc;i++){ int cd=cand[i]; int s=0;
      for(int k=0;k<6;k++){int u=nbr[cd][k]; if(cnt[u]==0) s++;} sc[i]=s; }
    /* randomize slightly */
    for(int i=nc-1;i>0;i--){ int j=rndint(i+1); int t=cand[i];cand[i]=cand[j];cand[j]=t; int u=sc[i];sc[i]=sc[j];sc[j]=u; }
    /* insertion sort descending by score */
    for(int i=1;i<nc;i++){ int cv=cand[i],sv=sc[i],j=i-1; while(j>=0&&sc[j]<sv){cand[j+1]=cand[j];sc[j+1]=sc[j];j--;} cand[j+1]=cv;sc[j+1]=sv; }
    for(int i=0;i<nc;i++){
      int cd=cand[i];
      addv(cd);
      if(end){ path[++hi]=cd; } else { path[--lo]=cd; }
      int stop=dfs(depth+1);
      if(end){ hi--; } else { lo++; }
      remv(cd);
      if(stop) return 1;
    }
  }
  return 0;
}

int main(int argc,char**argv){
  rngstate=argc>1?strtoull(argv[1],0,10):12345;
  tlimit=argc>2?atof(argv[2]):5.0;
  RANDP=argc>3?atof(argv[3]):0.2;
  if(!rngstate) rngstate=88172645463325252ULL;
  for(int x=0;x<X;x++)for(int y=0;y<Y;y++)for(int z=0;z<Z;z++){
    int v=vid(x,y,z);
    int nx[6]={ (x+1)%X,(x+X-1)%X,x,x,x,x };
    int ny[6]={ y,y,(y+1)%Y,(y+Y-1)%Y,y,y };
    int nz[6]={ z,z,z,z,(z+1)%Z,(z+Z-1)%Z };
    for(int k=0;k<6;k++){int u=vid(nx[k],ny[k],nz[k]); nbr[v][k]=u; adjm[v][u>>6]|=1ULL<<(u&63);}
  }
  t0=clock();
  int restarts=0;
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>tlimit) break;
    restarts++;
    memset(cnt,0,sizeof cnt); memset(used,0,sizeof used); memset(one,0,sizeof one);
    int s=rndint(N);
    lo=hi=N; path[N]=s; addv(s);
    dfs(0);
    if(restarts%50==0){ printf("t=%.2f best=%d restarts=%d nodes=%lld\n",el,bestlen,restarts,nodes); fflush(stdout);}
  }
  printf("FINAL best=%d nodes=%lld restarts=%d\n",bestlen,nodes,restarts);
  FILE*f=fopen(argv[4]?argv[4]:"/tmp/best.txt","w");
  for(int i=0;i<bestlen;i++){int v=bestpath[i]; int x=v/(Y*Z), r=v%(Y*Z), y=r/Z, z=r%Z; fprintf(f,"%d %d %d\n",x,y,z);}
  fclose(f);
  return 0;
}
