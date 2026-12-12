#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define NV (NX*NY*NZ)

static int nbr[NV][6];
static int arr[NV*2]; /* deque storage */
static int lo, hi;
static int inpath[NV];   /* index into arr or -1 */
static int cnt[NV];      /* number of neighbors in path */
static int best[NV], bestlen;
static double tlimit;

static inline int vid(int x,int y,int z){return (x*NY+y)*NZ+z;}

static unsigned long rng_state = 88172645463325252UL;
static inline unsigned long xrnd(void){ rng_state^=rng_state<<13; rng_state^=rng_state>>7; rng_state^=rng_state<<17; return rng_state; }
static inline int rnd(int n){ return (int)(xrnd()%(unsigned long)n); }

static void build(void){
  int x,y,z,k=0;
  for(x=0;x<NX;x++)for(y=0;y<NY;y++)for(z=0;z<NZ;z++){
    int v=vid(x,y,z);k=0;
    nbr[v][k++]=vid((x+1)%NX,y,z);
    nbr[v][k++]=vid((x+NX-1)%NX,y,z);
    nbr[v][k++]=vid(x,(y+1)%NY,z);
    nbr[v][k++]=vid(x,(y+NY-1)%NY,z);
    nbr[v][k++]=vid(x,y,(z+1)%NZ);
    nbr[v][k++]=vid(x,y,(z+NZ-1)%NZ);
  }
}

static void add_vertex(int v){
  inpath[v]=hi; arr[hi++]=v;
  for(int i=0;i<6;i++){int w=nbr[v][i]; if(inpath[w]<0) cnt[w]++;}
}
static void add_front(int v){
  inpath[v]=lo; arr[--lo]=v;
  for(int i=0;i<6;i++){int w=nbr[v][i]; if(inpath[w]<0) cnt[w]++;}
}
static void pop_back(void){
  int v=arr[hi-1]; hi--; inpath[v]=-1;
  for(int i=0;i<6;i++){int w=nbr[v][i]; if(inpath[w]<0) cnt[w]--;}
}
static void pop_front(void){
  int v=arr[lo]; inpath[v]=-1; lo++;
  for(int i=0;i<6;i++){int w=nbr[v][i]; if(inpath[w]<0) cnt[w]--;}
}

static int plen(void){ return hi-lo; }

/* candidates for extension */
static int ext_back(int *cand){
  int v=arr[hi-1], n=0;
  for(int i=0;i<6;i++){int w=nbr[v][i]; if(inpath[w]<0 && cnt[w]==1) cand[n++]=w;}
  return n;
}
static int ext_front(int *cand){
  int v=arr[lo], n=0;
  for(int i=0;i<6;i++){int w=nbr[v][i]; if(inpath[w]<0 && cnt[w]==1) cand[n++]=w;}
  return n;
}

static void greedy_fill(void){
  int cb[6], cf[6];
  for(;;){
    int nb=ext_back(cb), nf=ext_front(cf);
    if(nb==0 && nf==0) return;
    if(nb==0){ add_front(cf[rnd(nf)]); continue; }
    if(nf==0){ add_vertex(cb[rnd(nb)]); continue; }
    if(rnd(2)) add_vertex(cb[rnd(nb)]); else add_front(cf[rnd(nf)]);
  }
}

static void save_best(void){
  FILE*f=fopen("/work/best.txt","w");
  for(int i=0;i<bestlen;i++){
    int v=best[i];
    fprintf(f,"%d %d %d\n", v/(NY*NZ), (v/NZ)%NY, v%NZ);
  }
  fclose(f);
  f=fopen("/work/bestlen.txt","w"); fprintf(f,"%d\n",bestlen); fclose(f);
}

static void reset_all(void){
  memset(inpath,0xff,sizeof(inpath));
  memset(cnt,0,sizeof(cnt));
  lo=NV; hi=NV;
}

static void copy_to_best(void){
  int n=plen();
  for(int i=0;i<n;i++) best[i]=arr[lo+i];
  bestlen=n;
}

static double now(void){ return (double)clock()/CLOCKS_PER_SEC; }

int main(int argc,char**argv){
  build();
  tlimit = argc>1? atof(argv[1]) : 5.0;
  if(argc>2) rng_state = strtoul(argv[2],0,10)*2654435761UL+12345;
  bestlen=0;
  double t0=now();
  long iters=0;
  while(now()-t0 < tlimit){
    /* random restart with greedy fill */
    reset_all();
    int start=rnd(NV);
    add_vertex(start);
    greedy_fill();
    if(plen()>bestlen){ copy_to_best(); save_best(); }
    /* iterated local search from this path */
    for(int r=0;r<200;r++){
      int len=plen();
      if(len<4) break;
      /* kick: remove k from a random end */
      int k=1+rnd(6);
      int side=rnd(2);
      for(int i=0;i<k && plen()>2;i++){ if(side) pop_back(); else pop_front(); }
      greedy_fill();
      int nl=plen();
      if(nl>bestlen){ copy_to_best(); save_best(); }
      if(nl<len){ /* accept worse rarely? restart from best */
        if(rnd(4)==0){ /* keep */ } else {
          /* revert to best */
          reset_all();
          for(int i=0;i<bestlen;i++) add_vertex(best[i]);
        }
      }
      iters++;
    }
    iters++;
  }
  save_best();
  fprintf(stderr,"best=%d iters=%ld time=%.2f\n",bestlen,iters,now()-t0);
  return 0;
}
