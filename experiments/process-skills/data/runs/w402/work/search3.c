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
static int zc;
static long long nodes, budget;
static int done;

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
static void reset(void){ memset(in,0,sizeof(in)); memset(cnt,0,sizeof(cnt)); L=0; zc=N; }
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
static int policymode=0;
static void grow(void){
  while(1){
    int u=path[L-1];
    int cand[6], nc=0;
    for(int i=0;i<6;i++){ int w=nb[u][i]; if(!in[w] && cnt[w]==1) cand[nc++]=w; }
    if(!nc) return;
    int pick;
    if(policymode==0) pick=cand[rnd()%nc];
    else {
      int bv=99,bi=0,ties=0;
      for(int i=0;i<nc;i++){ int o=onward(cand[i]); if(o<bv){bv=o;bi=i;ties=1;} else if(o==bv){ties++; if(rnd()%ties==0) bi=i;} }
      if(policymode==2 && (rnd()&1)) pick=cand[rnd()%nc]; else pick=cand[bi];
    }
    addv(pick);
  }
}
static void dfs(void){
  if(L>bestlen){ bestlen=L; memcpy(best,path,sizeof(int)*L); savebest(); }
  if(nodes>budget || done) return;
  if(L+1+zc <= bestlen) return;
  int u=path[L-1];
  int cand[6], ncn=0;
  for(int i=0;i<6;i++){ int w=nb[u][i]; if(!in[w] && cnt[w]==1) cand[ncn++]=w; }
  if(!ncn) return;
  int sc[6];
  for(int i=0;i<ncn;i++) sc[i]=onward(cand[i]);
  for(int i=1;i<ncn;i++){ int c=cand[i], s=sc[i], j=i-1;
    while(j>=0 && sc[j]>s){ cand[j+1]=cand[j]; sc[j+1]=sc[j]; j--; }
    cand[j+1]=c; sc[j+1]=s; }
  if(ncn>1 && (rnd()&1)){ int t=cand[0]; cand[0]=cand[1]; cand[1]=t; }
  for(int i=0;i<ncn;i++){
    addv(cand[i]); nodes++;
    dfs();
    remv();
    if(nodes>budget || done) return;
  }
}
int main(int argc,char**argv){
  unsigned seed = argc>1? (unsigned)strtoul(argv[1],0,10):12345;
  tlimit = argc>2? atof(argv[2]):10.0;
  int B = argc>3? atoi(argv[3]):3000;
  policymode = argc>4? atoi(argv[4]):2;
  rs = seed*2654435761ULL+88172645463325252ULL; if(!rs) rs=1;
  build(); bestlen=0; reset();
  clock_gettime(CLOCK_MONOTONIC,&t0);
  /* initial: greedy restarts */
  long long it=0;
  while(now()<tlimit*0.05){
    reset();
    addv(rnd()%N); grow();
    if(L>bestlen){ bestlen=L; memcpy(best,path,sizeof(int)*L); savebest(); }
  }
  fprintf(stderr,"initial best %d\n",bestlen);
  /* LNS with dfs */
  long long lns=0; int stall=0;
  while(now()<tlimit){
    /* choose prefix length p of best */
    int p;
    unsigned r=rnd()%100;
    if(r<50) p = bestlen - 1 - (int)(rnd()% (unsigned)(bestlen/2>2?bestlen/2:2));
    else if(r<85) p = (int)(rnd()% (unsigned)bestlen);
    else p = bestlen; /* pure extend attempt */
    if(p<1) p=1;
    /* maybe reverse orientation */
    int tmp[N]; int rev = (rnd()&1);
    if(rev){ for(int i=0;i<bestlen;i++) tmp[i]=best[bestlen-1-i]; memcpy(best,tmp,sizeof(int)*bestlen); }
    reset();
    for(int i=0;i<p;i++) addv(best[i]);
    nodes=0; budget=B; done=0;
    dfs();
    lns++;
    if(bestlen> (int)0) {}
    if(L>bestlen){ }
    if(lns%500==0) fprintf(stderr,"%.2f best %d lns %lld\n",now(),bestlen,lns);
  }
  fprintf(stderr,"final best %d lns %lld\n",bestlen,lns);
  savebest();
  return 0;
}
