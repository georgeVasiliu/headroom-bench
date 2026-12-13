#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define NV (NX*NY*NZ)

static int nbr[NV][6];
static int pos[NV], cnt[NV];
static int buf[2*NV+16], head, tail, len;
static int bestPath[NV], bestLen, startLen;
static long nodes, nodeLimit;
static unsigned rngs = 12345u;
static int heur = 0;      /* 0 = min free nbrs (Warnsdorff), 1 = max, 2 = random */
static int jitter = 0;    /* random jitter added to key */
static const char *outfile = "best.txt";

static inline unsigned rnd(void){ rngs ^= rngs<<13; rngs ^= rngs>>17; rngs ^= rngs<<5; return rngs; }
static inline int vid(int x,int y,int z){ return (x*NY+y)*NZ+z; }

static void buildNbrs(void){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=vid(x,y,z), k=0;
    nbr[v][k++]=vid((x+1)%NX,y,z);
    nbr[v][k++]=vid((x+NX-1)%NX,y,z);
    nbr[v][k++]=vid(x,(y+1)%NY,z);
    nbr[v][k++]=vid(x,(y+NY-1)%NY,z);
    nbr[v][k++]=vid(x,y,(z+1)%NZ);
    nbr[v][k++]=vid(x,y,(z+NZ-1)%NZ);
  }
}

static inline void addBack(int v){
  int *nb=nbr[v];
  for(int k=0;k<6;k++) cnt[nb[k]]++;
  pos[v]=1; buf[tail++]=v; len++;
}
static inline void addFront(int v){
  int *nb=nbr[v];
  for(int k=0;k<6;k++) cnt[nb[k]]++;
  pos[v]=1; buf[--head]=v; len++;
}
static inline void remBack(void){
  int v=buf[--tail]; len--; pos[v]=-1;
  int *nb=nbr[v];
  for(int k=0;k<6;k++) cnt[nb[k]]--;
}
static inline void remFront(void){
  int v=buf[head++]; len--; pos[v]=-1;
  int *nb=nbr[v];
  for(int k=0;k<6;k++) cnt[nb[k]]--;
}

static inline int freeNbrs(int v){
  int c=0;
  for(int k=0;k<6;k++) if(pos[nbr[v][k]]<0) c++;
  return c;
}

/* candidate list: vertex + side (0=front,1=back) */
static void dfs(void){
  if(len>bestLen){
    bestLen=len;
    memcpy(bestPath, buf+head, len*sizeof(int));
    if(bestLen>startLen) { /* nothing here; saving handled outside */ }
  }
  if(++nodes>nodeLimit) return;
  int cv[16], cs[16], ck[16], nc=0;
  int e0=buf[head], e1=buf[tail-1];
  /* front end */
  {
    int *nb=nbr[e0];
    for(int k=0;k<6;k++){
      int w=nb[k];
      if(pos[w]<0 && cnt[w]==1){
        int f=freeNbrs(w);
        cv[nc]=w; cs[nc]=0;
        ck[nc]= (heur==0)? f : (heur==1? -f : 0);
        if(jitter) ck[nc]+= (int)(rnd()% (unsigned)jitter);
        nc++;
      }
    }
  }
  if(len>1){
    int *nb=nbr[e1];
    for(int k=0;k<6;k++){
      int w=nb[k];
      if(pos[w]<0 && cnt[w]==1){
        int f=freeNbrs(w);
        cv[nc]=w; cs[nc]=1;
        ck[nc]= (heur==0)? f : (heur==1? -f : 0);
        if(jitter) ck[nc]+= (int)(rnd()% (unsigned)jitter);
        nc++;
      }
    }
  }
  /* insertion sort by key asc */
  for(int i=1;i<nc;i++){
    int v=cv[i], s=cs[i], kk=ck[i], j=i-1;
    while(j>=0 && ck[j]>kk){ cv[j+1]=cv[j]; cs[j+1]=cs[j]; ck[j+1]=ck[j]; j--; }
    cv[j+1]=v; cs[j+1]=s; ck[j+1]=kk;
  }
  for(int i=0;i<nc;i++){
    if(nodes>nodeLimit) return;
    if(cs[i]==0){ addFront(cv[i]); dfs(); remFront(); }
    else { addBack(cv[i]); dfs(); remBack(); }
  }
}

static void clearState(void){
  memset(pos,0xff,sizeof(int)*NV);
  memset(cnt,0,sizeof(int)*NV);
  head=NV; tail=NV; len=0;
}

static void saveBest(void){
  FILE *f=fopen(outfile,"w");
  if(!f) return;
  for(int i=0;i<bestLen;i++){
    int v=bestPath[i];
    fprintf(f,"%d %d %d\n", v/(NY*NZ), (v/NZ)%NY, v%NZ);
  }
  fclose(f);
}

static int cmpInt(const void*a,const void*b){ return (*(const int*)a)-(*(const int*)b); }

static void loadFile(const char *fn){
  FILE *f=fopen(fn,"r");
  clearState();
  if(!f) return;
  int x,y,z;
  while(fscanf(f,"%d %d %d",&x,&y,&z)==3){
    if(x<0||x>=NX||y<0||y>=NY||z<0||z>=NZ) continue;
    addBack(vid(x,y,z));
  }
  fclose(f);
  if(len>bestLen){ bestLen=len; memcpy(bestPath,buf+head,len*sizeof(int)); }
}

int main(int argc,char**argv){
  double tlimit = (argc>1)? atof(argv[1]) : 10.0;
  if(argc>2) rngs = (unsigned)strtoul(argv[2],0,10)*2654435761u + 1u;
  if(argc>3) heur = atoi(argv[3]);
  if(argc>4) jitter = atoi(argv[4]);
  if(argc>5) outfile = argv[5];
  if(argc>6) loadFile(argv[6]);
  buildNbrs();
  clock_t t0=clock();
  int globalBest = bestLen;
  if(globalBest>0) saveBest();
  long iter=0;
  int maxCut = 12;
  while(1){
    double el = (double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>tlimit) break;
    /* build base state */
    if(len==0 || (rnd()%64)==0){
      /* fresh restart from single random vertex */
      clearState();
      int v = (int)(rnd()%NV);
      addBack(v);
    } else {
      /* rebuild from incumbent bestPath */
      clearState();
      for(int i=0;i<bestLen;i++) addBack(bestPath[i]);
    }
    startLen = len;
    bestLen = len;
    memcpy(bestPath, buf+head, len*sizeof(int));
    /* cut r from a random end */
    int r = 1 + (int)(rnd()% (unsigned)maxCut);
    if(r>len-1) r=len-1;
    if(r<0) r=0;
    int side = rnd()&1;
    for(int i=0;i<r;i++){ if(side) remBack(); else remFront(); }
    nodes=0;
    nodeLimit = 200000;
    dfs();
    if(bestLen>globalBest){
      globalBest=bestLen;
      saveBest();
      fprintf(stderr,"iter %ld len %d  t=%.1f\n", iter, globalBest, el);
      fflush(stderr);
    }
    iter++;
  }
  fprintf(stderr,"done iters=%ld best=%d\n", iter, globalBest);
  saveBest();
  return 0;
}
