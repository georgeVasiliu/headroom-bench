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
static int foundPath[NV], foundLen, recordMin;
static int curPath[NV], curLen;
static long nodes, nodeLimit;
static unsigned rngs = 12345u;
static int heur = 0;
static const char *outfile = "best.txt";
static int maxCut = 12;
static long iter = 0;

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
  int *nb=nbr[v]; for(int k=0;k<6;k++) cnt[nb[k]]++;
  pos[v]=1; buf[tail++]=v; len++;
}
static inline void addFront(int v){
  int *nb=nbr[v]; for(int k=0;k<6;k++) cnt[nb[k]]++;
  pos[v]=1; buf[--head]=v; len++;
}
static inline void remBack(void){
  int v=buf[--tail]; len--; pos[v]=-1;
  int *nb=nbr[v]; for(int k=0;k<6;k++) cnt[nb[k]]--;
}
static inline void remFront(void){
  int v=buf[head++]; len--; pos[v]=-1;
  int *nb=nbr[v]; for(int k=0;k<6;k++) cnt[nb[k]]--;
}
static inline int freeNbrs(int v){
  int c=0; for(int k=0;k<6;k++) if(pos[nbr[v][k]]<0) c++;
  return c;
}

static void dfs(void){
  if(len>foundLen || (len==foundLen && foundLen>=recordMin && (rnd()&7)==0)){
    foundLen=len; memcpy(foundPath, buf+head, len*sizeof(int));
  }
  if(++nodes>nodeLimit) return;
  int cv[16], cs[16], ck[16], nc=0;
  int e0=buf[head], e1=buf[tail-1];
  {
    int *nb=nbr[e0];
    for(int k=0;k<6;k++){ int w=nb[k];
      if(pos[w]<0 && cnt[w]==1){ cv[nc]=w; cs[nc]=0; ck[nc]= (heur==0)? freeNbrs(w) : -freeNbrs(w); nc++; } }
  }
  if(len>1){
    int *nb=nbr[e1];
    for(int k=0;k<6;k++){ int w=nb[k];
      if(pos[w]<0 && cnt[w]==1){ cv[nc]=w; cs[nc]=1; ck[nc]= (heur==0)? freeNbrs(w) : -freeNbrs(w); nc++; } }
  }
  for(int i=nc-1;i>0;i--){ int j=(int)(rnd()%(unsigned)(i+1)); int t=cv[i];cv[i]=cv[j];cv[j]=t; t=cs[i];cs[i]=cs[j];cs[j]=t; t=ck[i];ck[i]=ck[j];ck[j]=t; }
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
  memset(pos,0xff,sizeof(int)*NV); memset(cnt,0,sizeof(int)*NV);
  head=NV; tail=NV; len=0;
}
static void savePath(const char *fn, int *p, int n){
  FILE *f=fopen(fn,"w"); if(!f) return;
  for(int i=0;i<n;i++){ int v=p[i]; fprintf(f,"%d %d %d\n", v/(NY*NZ), (v/NZ)%NY, v%NZ); }
  fclose(f);
}
static void loadFile(const char *fn){
  FILE *f=fopen(fn,"r"); clearState(); if(!f) return;
  int x,y,z;
  while(fscanf(f,"%d %d %d",&x,&y,&z)==3){
    if(x<0||x>=NX||y<0||y>=NY||z<0||z>=NZ) continue;
    addBack(vid(x,y,z));
  }
  fclose(f);
  if(len>curLen){ curLen=len; memcpy(curPath,buf+head,len*sizeof(int)); }
}

/* returns length of best extension found (in foundPath) */
static int lns(int cutFront, int cutBack, long budget){
  clearState();
  for(int i=0;i<curLen;i++) addBack(curPath[i]);
  for(int i=0;i<cutFront;i++) remFront();
  for(int i=0;i<cutBack;i++) remBack();
  foundLen=len; memcpy(foundPath, buf+head, len*sizeof(int));
  recordMin=len;
  nodes=0; nodeLimit=budget;
  dfs();
  return foundLen;
}

int main(int argc,char**argv){
  double tlimit = (argc>1)? atof(argv[1]) : 10.0;
  if(argc>2) rngs = (unsigned)strtoul(argv[2],0,10)*2654435761u + 12345u;
  if(argc>3) heur = atoi(argv[3]);
  if(argc>4) maxCut = atoi(argv[4]);
  if(argc>5) outfile = argv[5];
  long budget = (argc>6)? atol(argv[6]) : 200000;
  if(argc>7) loadFile(argv[7]);
  buildNbrs();
  clock_t t0=clock();
  /* initial construction */
  if(curLen==0){
    clearState(); addBack((int)(rnd()%NV));
    lns(0,0,budget);
    curLen=foundLen; memcpy(curPath,foundPath,foundLen*sizeof(int));
  }
  int globalBest=curLen;
  savePath(outfile,curPath,curLen);
  long noImp=0;
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>tlimit) break;
    if(noImp>20000){
      /* full restart */
      clearState(); addBack((int)(rnd()%NV));
      foundLen=1; memcpy(foundPath,buf+head,sizeof(int)); recordMin=1; nodes=0; nodeLimit=budget*4;
      dfs();
      noImp=0;
      if(foundLen>=curLen){ curLen=foundLen; memcpy(curPath,foundPath,foundLen*sizeof(int)); }
    } else {
      int r1=0,r2=0;
      int r=1+(int)(rnd()%(unsigned)maxCut);
      if(rnd()&1) r1=r; else r2=r;
      if(r1>curLen-1) r1=curLen-1;
      if(r2>curLen-1) r2=curLen-1;
      lns(r1,r2,budget);
      if(foundLen>curLen){
        curLen=foundLen; memcpy(curPath,foundPath,foundLen*sizeof(int)); noImp=0;
      } else if(foundLen==curLen){
        curLen=foundLen; memcpy(curPath,foundPath,foundLen*sizeof(int)); noImp++;
      } else {
        noImp++;
        if((rnd()%100)<5){ curLen=foundLen; memcpy(curPath,foundPath,foundLen*sizeof(int)); }
      }
    }
    if(curLen>globalBest){
      globalBest=curLen; savePath(outfile,curPath,curLen);
      double el2=(double)(clock()-t0)/CLOCKS_PER_SEC;
      fprintf(stderr,"iter %ld len %d t=%.1f\n",iter,globalBest,el2); fflush(stderr);
    }
    iter++;
  }
  fprintf(stderr,"done iters=%ld best=%d\n",iter,globalBest);
  savePath(outfile,curPath,curLen);
  return 0;
}
