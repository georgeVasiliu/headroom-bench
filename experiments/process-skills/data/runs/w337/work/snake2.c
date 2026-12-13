#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define NV (NX*NY*NZ)

static int nbr[NV][6];
static int arr[NV*2];
static int lo, hi;
static int inpath[NV];
static int cnt[NV];
static int best[NV], bestlen;
static double tlimit;
static long iters;

static inline int vid(int x,int y,int z){return (x*NY+y)*NZ+z;}

static unsigned long rng_state = 88172645463325252UL;
static inline unsigned long xrnd(void){ rng_state^=rng_state<<13; rng_state^=rng_state>>7; rng_state^=rng_state<<17; return rng_state; }
static inline int rnd(int n){ return (int)(xrnd()%(unsigned long)n); }

static void build(void){
  int x,y,z;
  for(x=0;x<NX;x++)for(y=0;y<NY;y++)for(z=0;z<NZ;z++){
    int v=vid(x,y,z),k=0;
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

/* Warnsdorff score of candidate w (not in path, cnt[w]==1 adjacent to end) */
static int wscore(int w){
  /* temporarily add w */
  int s=0;
  int oldcnt[6]; int idx[6]; int m=0;
  for(int i=0;i<6;i++){int u=nbr[w][i]; if(inpath[u]<0){ idx[m]=u; oldcnt[m]=cnt[u]; cnt[u]++; m++; }}
  for(int i=0;i<6;i++){int u=nbr[w][i]; if(inpath[u]<0 && u!=w){ /* u not in path */ }
  }
  /* count vertices x not in path, x!=w, adjacent to w, with cnt[x]==1 -> onward moves */
  /* Note: after adding w, vertices adjacent to w have cnt incremented; those with cnt==1 are onward candidates */
  for(int i=0;i<6;i++){int u=nbr[w][i]; if(inpath[u]<0 && cnt[u]==1) s++;}
  for(int i=0;i<m;i++) cnt[idx[i]]=oldcnt[i];
  return s;
}

static int extend_one(int back, int usewarn, int noise){
  int v = back? arr[hi-1] : arr[lo];
  int cand[6], sc[6], n=0;
  for(int i=0;i<6;i++){int w=nbr[v][i]; if(inpath[w]<0 && cnt[w]==1){ cand[n]=w; sc[n]= wscore(w); n++; }}
  if(n==0) return 0;
  int pick=0;
  if(usewarn){
    int bests=1000;
    for(int i=0;i<n;i++) if(sc[i]<bests) bests=sc[i];
    int ties[6],nt=0;
    for(int i=0;i<n;i++) if(sc[i]<=bests+noise) ties[nt++]=i;
    pick=ties[rnd(nt)];
  } else pick=rnd(n);
  if(back) add_vertex(cand[pick]); else add_front(cand[pick]);
  return 1;
}

static void greedy_fill(int usewarn,int noise){
  for(;;){
    int b=0,f=0;
    /* check availability */
    { int v=arr[hi-1]; for(int i=0;i<6;i++){int w=nbr[v][i]; if(inpath[w]<0&&cnt[w]==1){b=1;break;}} }
    { int v=arr[lo]; for(int i=0;i<6;i++){int w=nbr[v][i]; if(inpath[w]<0&&cnt[w]==1){f=1;break;}} }
    if(!b&&!f) return;
    if(!b){ extend_one(0,usewarn,noise); continue; }
    if(!f){ extend_one(1,usewarn,noise); continue; }
    if(rnd(2)) extend_one(1,usewarn,noise); else extend_one(0,usewarn,noise);
  }
}

static void save_best(void){
  FILE*f=fopen("/work/best.txt","w");
  for(int i=0;i<bestlen;i++){int v=best[i];fprintf(f,"%d %d %d\n", v/(NY*NZ),(v/NZ)%NY,v%NZ);}
  fclose(f);
  f=fopen("/work/bestlen.txt","w"); fprintf(f,"%d\n",bestlen); fclose(f);
}
static void reset_all(void){ memset(inpath,0xff,sizeof(inpath)); memset(cnt,0,sizeof(cnt)); lo=NV;hi=NV; }
static void copy_to_best(void){ int n=plen(); for(int i=0;i<n;i++) best[i]=arr[lo+i]; bestlen=n; }
static void load_best(void){ reset_all(); for(int i=0;i<bestlen;i++) add_vertex(best[i]); }
static double now(void){ return (double)clock()/CLOCKS_PER_SEC; }

int main(int argc,char**argv){
  build();
  tlimit = argc>1? atof(argv[1]) : 5.0;
  if(argc>2) rng_state = strtoul(argv[2],0,10)*2654435761UL+12345;
  bestlen=0;
  double t0=now();
  while(now()-t0<tlimit){
    reset_all();
    add_vertex(rnd(NV));
    greedy_fill(1,0);
    if(plen()>bestlen){copy_to_best();save_best();}
    /* ILS */
    for(int r=0;r<300;r++){
      int len=plen();
      if(len<6) break;
      int k=1+rnd(8);
      int side=rnd(2);
      for(int i=0;i<k&&plen()>2;i++){ if(side)pop_back(); else pop_front(); }
      greedy_fill(1, rnd(3)==0?1:0);
      int nl=plen();
      if(nl>bestlen){copy_to_best();save_best();}
      if(nl<len && rnd(3)) load_best();
      iters++;
    }
    iters++;
  }
  save_best();
  fprintf(stderr,"best=%d iters=%ld time=%.2f\n",bestlen,iters,now()-t0);
  return 0;
}
