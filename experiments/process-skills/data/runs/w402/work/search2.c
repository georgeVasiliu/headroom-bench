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
static int zc; /* # vertices not in path with cnt==0 */
static long long nodes, budget;

static inline unsigned rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>16); }
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return (t.tv_sec-t0.tv_sec)+1e-9*(t.tv_nsec-t0.tv_nsec); }
static inline int idx(int x,int y,int z){ return (x*NY+y)*NZ+z; }

static void build(void){
  int x,y,z;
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
  if(cnt[w]==0) zc--;
  for(int i=0;i<6;i++){ int v=nb[w][i]; if(cnt[v]==0) zc--; cnt[v]++; }
  path[L++]=w;
}
static inline void remv(void){
  int w=path[--L];
  in[w]=0;
  for(int i=0;i<6;i++){ int v=nb[w][i]; cnt[v]--; if(cnt[v]==0) zc++; }
  if(cnt[w]==0) zc++;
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

static inline int onward(int w){
  int c=0;
  for(int i=0;i<6;i++){ int v=nb[w][i]; if(!in[v] && cnt[v]==0) c++; }
  return c;
}

/* recursive DFS with budget and bound */
static void dfs(void){
  if(L>bestlen){ bestlen=L; memcpy(best,path,sizeof(int)*L); savebest();
    fprintf(stderr,"%.2f new best %d nodes %lld\n",now(),bestlen,nodes); }
  if(nodes>budget) return;
  if(now()>tlimit) return;
  /* bound */
  if(L+1+zc <= bestlen) return;
  int u=path[L-1];
  int cand[6], ncn=0;
  for(int i=0;i<6;i++){ int w=nb[u][i]; if(!in[w] && cnt[w]==1) cand[ncn++]=w; }
  if(!ncn) return;
  int sc[6];
  for(int i=0;i<ncn;i++) sc[i]=onward(cand[i]);
  /* sort by score ascending, with random jitter */
  for(int i=1;i<ncn;i++){ int c=cand[i], s=sc[i], j=i-1;
    while(j>=0 && sc[j]>s){ cand[j+1]=cand[j]; sc[j+1]=sc[j]; j--; }
    cand[j+1]=c; sc[j+1]=s; }
  /* random swap of first two sometimes */
  if(ncn>1 && (rnd()&3)==0){ int t=cand[0]; cand[0]=cand[1]; cand[1]=t; }
  for(int i=0;i<ncn;i++){
    addv(cand[i]); nodes++;
    dfs();
    remv();
    if(nodes>budget || now()>tlimit) return;
  }
}

int main(int argc,char**argv){
  unsigned seed = argc>1? (unsigned)strtoul(argv[1],0,10):12345;
  tlimit = argc>2? atof(argv[2]):10.0;
  budget = argc>3? atoll(argv[3]):200000;
  rs = seed*2654435761ULL+88172645463325252ULL; if(!rs) rs=1;
  build();
  bestlen=0;
  clock_gettime(CLOCK_MONOTONIC,&t0);
  memset(in,0,sizeof(in)); memset(cnt,0,sizeof(cnt)); L=0; zc=N;
  long long restarts=0;
  while(now()<tlimit){
    /* reset */
    for(int i=L-1;i>=0;i--) remv();
    L=0;
    int s=rnd()%N;
    addv(s); nodes=0;
    dfs();
    restarts++;
  }
  fprintf(stderr,"final best %d restarts %lld\n",bestlen,restarts);
  savebest();
  return 0;
}
