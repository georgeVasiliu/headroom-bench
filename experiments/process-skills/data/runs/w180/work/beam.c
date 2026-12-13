#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)
#define MAXLEN 400

static int nb[N][6];
static inline int vidx(int x,int y,int z){return (x*NY+y)*NZ+z;}

static unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long xr(void){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate;}
static inline int rnd(int n){ return (int)(xr()%(unsigned long long)n); }

static signed char inpath[N];
static signed char cnt[N];
static int zc;
static int buf[2*N];
static int blo, bhi;

static unsigned long long rhash[N];

/* ---- state maintenance on the working buffer ---- */
static inline void add_vertex(int v,int front){
  if(cnt[v]==0) zc--;
  inpath[v]=1;
  for(int j=0;j<6;j++){ int w=nb[v][j]; if(!inpath[w]&&cnt[w]==0) zc--; cnt[w]++; }
  if(front) buf[--blo]=v; else buf[bhi++]=v;
}
static inline void remove_back(void){ int v=buf[bhi-1]; inpath[v]=0; for(int j=0;j<6;j++){int w=nb[v][j]; cnt[w]--; if(!inpath[w]&&cnt[w]==0) zc++;} if(cnt[v]==0) zc++; bhi--; }
static inline void remove_front(void){ int v=buf[blo]; inpath[v]=0; for(int j=0;j<6;j++){int w=nb[v][j]; cnt[w]--; if(!inpath[w]&&cnt[w]==0) zc++;} if(cnt[v]==0) zc++; blo++; }

/* candidates from both ends; returns count, fills cv[] and cf[] */
static inline int cands(int *cv, signed char *cf){
  int n=0;
  int u=buf[blo];
  for(int i=0;i<6;i++){ int v=nb[u][i]; if(!inpath[v]&&cnt[v]==1){ cv[n]=v; cf[n]=1; n++; } }
  u=buf[bhi-1];
  for(int i=0;i<6;i++){ int v=nb[u][i]; if(!inpath[v]&&cnt[v]==1){ cv[n]=v; cf[n]=0; n++; } }
  return n;
}

/* ---- beam tree nodes ---- */
typedef struct { int parent; int v; signed char front; } Node;
static Node *nodes; static long nodeCount, nodeCap;

static int chain[MAXLEN+2];

static int reconstruct(int node){ /* fills buf[blo..bhi) */
  int c=0;
  while(node>=0){ chain[c++]=node; node=nodes[node].parent; }
  blo=bhi=N;
  for(int i=c-1;i>=0;i--){ int id=chain[i]; int v=nodes[id].v; if(nodes[id].front) buf[--blo]=v; else buf[bhi++]=v; }
  return c;
}

static int bestlen=0; static int bestP[MAXLEN];
static void record_best(void){
  int len=bhi-blo;
  if(len>bestlen){
    bestlen=len; memcpy(bestP,buf+blo,len*sizeof(int));
    FILE*f=fopen("best.tmp","w");
    for(int i=0;i<bestlen;i++){int v=bestP[i]; int z=v%NZ,y=(v/NZ)%NY,x=v/(NZ*NY); fprintf(f,"%d %d %d\n",x,y,z);}
    fclose(f); rename("best.tmp","best.txt");
  }
}

/* hash table for dedup */
static unsigned long long *hkeys; static int hcap;
static inline int htry(unsigned long long h){
  unsigned long long i = (h*0x9E3779B97F4A7C15ULL)>>20; i%=hcap;
  for(int k=0;k<4;k++){
    unsigned long long s=hkeys[i];
    if(s==0){ hkeys[i]=h?h:1; return 1; }
    if(s==h) return 0;
    i++; if(i>=hcap) i=0;
  }
  return 1;
}
static void hreset(void){ memset(hkeys,0,sizeof(unsigned long long)*hcap); }

/* child arrays */
static int *cnode; static int *ckey; static unsigned long long *chash; static int ccap;
static int *newbeam; static int beamcap;

int main(int argc,char**argv){
  int B = argc>1?atoi(argv[1]):500;
  int smode = argc>2?atoi(argv[2]):0;
  int runs = argc>3?atoi(argv[3]):1;
  int seed = argc>4?atoi(argv[4]):1;
  int keepfrac = argc>5?atoi(argv[5]):100;
  rngstate ^= (unsigned long long)seed*2654435761ULL + 999331ULL;
  for(int t=0;t<1000;t++) xr();
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=vidx(x,y,z); int k=0;
    nb[v][k++]=vidx((x+1)%NX,y,z); nb[v][k++]=vidx((x+NX-1)%NX,y,z);
    nb[v][k++]=vidx(x,(y+1)%NY,z); nb[v][k++]=vidx(x,(y+NY-1)%NY,z);
    nb[v][k++]=vidx(x,y,(z+1)%NZ); nb[v][k++]=vidx(x,y,(z+NZ-1)%NZ);
  }
  for(int v=0;v<N;v++){ unsigned long long h=xr(); rhash[v]=h|1ULL; }
  nodeCap=(long)B*12*(MAXLEN+4); nodes=malloc(sizeof(Node)*nodeCap);
  ccap=B*14+100; cnode=malloc(sizeof(int)*ccap); ckey=malloc(sizeof(int)*ccap); chash=malloc(sizeof(unsigned long long)*ccap);
  newbeam=malloc(sizeof(int)*(B+10));
  hcap=1; while(hcap< (unsigned)(B*20)) hcap<<=1; hkeys=calloc(hcap,sizeof(unsigned long long));
  int *beam=malloc(sizeof(int)*(B+10)); int beamn=0;
  clock_t t0=clock();
  for(int run=0;run<runs;run++){
    /* start: all single vertices (or random subset) */
    nodeCount=0; hreset();
    /* create level-0 nodes */
    int startv = (runs==1)? -1 : -1;
    beamn=0;
    for(int v=0;v<N;v++){
      if(nodeCount>=nodeCap) break;
      nodes[nodeCount].parent=-1; nodes[nodeCount].v=v; nodes[nodeCount].front=0;
      beam[beamn++]=nodeCount++;
    }
    int level=0;
    while(beamn>0){
      int nc=0;
      for(int bi=0;bi<beamn;bi++){
        int m=beam[bi];
        int len=reconstruct(m);
        if(len>bestlen) record_best();
        /* rebuild inpath/cnt/zc from buf */
        memset(inpath,0,sizeof(inpath)); memset(cnt,0,sizeof(cnt)); zc=N;
        for(int i=blo;i<bhi;i++){ int v=buf[i]; if(cnt[v]==0) zc--; inpath[v]=1; for(int j=0;j<6;j++){int w=nb[v][j]; if(!inpath[w]&&cnt[w]==0) zc--; cnt[w]++;} }
        unsigned long long ph=0; { int id=m; while(id>=0){ ph^=rhash[nodes[id].v]; id=nodes[id].parent; } }
        int cv[12]; signed char cf[12];
        int cn=cands(cv,cf);
        for(int i=0;i<cn;i++){
          if(nc>=ccap) break;
          int v=cv[i];
          int savedzc=zc;
          if(cf[i]) add_vertex(v,1); else add_vertex(v,0);
          int cv2[12]; signed char cf2[12];
          int c2=cands(cv2,cf2);
          int sc;
          if(smode==0) sc = c2 + zc;
          else if(smode==1) sc = c2;
          else if(smode==2) sc = zc;
          else if(smode==3) sc = 3*c2 + zc;
          else sc = c2 + 3*zc;
          if(cf[i]) remove_front(); else remove_back();
          zc=savedzc;
          if(sc<0) sc=0; if(sc>1000) sc=1000;
          if(nodeCount>=nodeCap) break;
          nodes[nodeCount].parent=m; nodes[nodeCount].v=v; nodes[nodeCount].front=cf[i];
          cnode[nc]=nodeCount++;
          ckey[nc]=sc*16 + rnd(16);
          chash[nc]=ph^rhash[v];
          nc++;
        }
      }
      /* dedup + select top B by key */
      int cntb[16000+1]; memset(cntb,0,sizeof(cntb));
      for(int i=0;i<nc;i++) cntb[ckey[i]>16000?16000:ckey[i]]++;
      /* cumulative from top */
      int need=B, thr=-1, acc=0;
      for(int k=16000;k>=0;k--){ acc+=cntb[k]; if(acc>=need){ thr=k; break; } }
      /* collect: keys > thr first, then fill from == thr in random order */
      hreset();
      beamn=0;
      int *nb2=newbeam;
      for(int i=0;i<nc;i++){
        if(ckey[i]>thr){ if(htry(chash[i])){ nb2[beamn++]=cnode[i]; if(beamn>=B) break; } }
      }
      if(beamn<B){
        /* shuffle candidates with key==thr */
        int poolcap=0;
        static int pool[200000]; 
        for(int i=0;i<nc;i++) if(ckey[i]==thr) pool[poolcap++]=i;
        for(int i=poolcap-1;i>0;i--){ int j=rnd(i+1); int t=pool[i]; pool[i]=pool[j]; pool[j]=t; }
        for(int i=0;i<poolcap&&beamn<B;i++){ int id=pool[i]; if(htry(chash[id])) nb2[beamn++]=cnode[id]; }
      }
      memcpy(beam,nb2,sizeof(int)*beamn);
      level++;
      if(keepfrac<100 && beamn>0){
        /* keep only a fraction to reduce diversity loss? not used much */
      }
    }
    fprintf(stderr,"run %d done level=%d best=%d t=%.2f\n",run,level,bestlen,((double)(clock()-t0))/CLOCKS_PER_SEC);
  }
  printf("%d\n",bestlen);
  return 0;
}
