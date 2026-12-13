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
static int buf[2*NV+16], head, tail, len;   /* working path */
static int foundPath[NV], foundLen;
static int curPath[NV], curLen;
static int bestPath[NV], bestLen;
static long nodes, nodeLimit;
static unsigned rngs = 88172645u;
static int heur = 0;
static const char *outfile = "best.txt";
static long iter = 0;
static double t0;

/* window-move globals */
static int gA, gBstart, gBlen, gBtip, gBdeg, gChainMax;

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
/* add vertex to state without putting it in buf (for the B-part) */
static inline void addState(int v){
  int *nb=nbr[v]; for(int k=0;k<6;k++) cnt[nb[k]]++;
  pos[v]=1;
}
static inline void remState(int v){
  int *nb=nbr[v]; for(int k=0;k<6;k++) cnt[nb[k]]--;
  pos[v]=-1;
}
static inline int freeNbrs(int v){
  int c=0; for(int k=0;k<6;k++) if(pos[nbr[v][k]]<0) c++;
  return c;
}

static void dfsTip(void){
  if(len>foundLen){
    foundLen=len; memcpy(foundPath, buf+head, len*sizeof(int));
  }
  if(++nodes>nodeLimit) return;
  int cv[16], cs[16], ck[16], nc=0;
  int e0=buf[head], e1=buf[tail-1];
  { int *nb=nbr[e0];
    for(int k=0;k<6;k++){ int w=nb[k];
      if(pos[w]<0 && cnt[w]==1){ cv[nc]=w; cs[nc]=0; ck[nc]= (heur==0)? freeNbrs(w) : -freeNbrs(w); nc++; } } }
  if(len>1){ int *nb=nbr[e1];
    for(int k=0;k<6;k++){ int w=nb[k];
      if(pos[w]<0 && cnt[w]==1){ cv[nc]=w; cs[nc]=1; ck[nc]= (heur==0)? freeNbrs(w) : -freeNbrs(w); nc++; } } }
  for(int i=nc-1;i>0;i--){ int j=(int)(rnd()%(unsigned)(i+1));
    int t=cv[i];cv[i]=cv[j];cv[j]=t; t=cs[i];cs[i]=cs[j];cs[j]=t; t=ck[i];ck[i]=ck[j];ck[j]=t; }
  for(int i=1;i<nc;i++){
    int v=cv[i], s=cs[i], kk=ck[i], j=i-1;
    while(j>=0 && ck[j]>kk){ cv[j+1]=cv[j]; cs[j+1]=cs[j]; ck[j+1]=ck[j]; j--; }
    cv[j+1]=v; cs[j+1]=s; ck[j+1]=kk;
  }
  for(int i=0;i<nc;i++){
    if(nodes>nodeLimit) return;
    if(cs[i]==0){ addFront(cv[i]); dfsTip(); remFront(); }
    else { addBack(cv[i]); dfsTip(); remBack(); }
  }
}

static void dfsWin(void){
  int t=buf[tail-1];
  { int *nb=nbr[t];
    for(int k=0;k<6;k++){ int w=nb[k];
      if(w==gBtip && cnt[w]==gBdeg+1){
        int cl = tail-(head+gA);
        int total = gA + cl + gBlen;
        if(total>foundLen){
          foundLen=total;
          int p=0;
          for(int i=0;i<gA;i++) foundPath[p++]=curPath[i];
          for(int i=head+gA;i<tail;i++) foundPath[p++]=buf[i];
          for(int i=0;i<gBlen;i++) foundPath[p++]=curPath[gBstart+i];
        }
      }
    } }
  int cl = tail-(head+gA);
  if(cl>=gChainMax) return;
  if(++nodes>nodeLimit) return;
  int cv[16], ck[16], nc=0;
  { int *nb=nbr[t];
    for(int k=0;k<6;k++){ int w=nb[k];
      if(pos[w]<0 && cnt[w]==1){ cv[nc]=w; ck[nc]= (heur==0)? freeNbrs(w) : -freeNbrs(w); nc++; } } }
  for(int i=nc-1;i>0;i--){ int j=(int)(rnd()%(unsigned)(i+1));
    int x=cv[i];cv[i]=cv[j];cv[j]=x; x=ck[i];ck[i]=ck[j];ck[j]=x; }
  for(int i=1;i<nc;i++){
    int v=cv[i], kk=ck[i], j=i-1;
    while(j>=0 && ck[j]>kk){ cv[j+1]=cv[j]; ck[j+1]=ck[j]; j--; }
    cv[j+1]=v; ck[j+1]=kk;
  }
  for(int i=0;i<nc;i++){
    if(nodes>nodeLimit) return;
    addBack(cv[i]); dfsWin(); remBack();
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

static void noteSolution(void){
  if(foundLen>bestLen){
    bestLen=foundLen; memcpy(bestPath,foundPath,foundLen*sizeof(int));
    savePath(outfile,bestPath,bestLen);
    fprintf(stderr,"iter %ld len %d t=%.1f\n",iter,bestLen,(double)(clock()-t0)/CLOCKS_PER_SEC);
    fflush(stderr);
  }
}

/* tip move: cut r1 from front and r2 from back, regrow both ends */
static int tipMove(int r1,int r2,long budget){
  clearState();
  for(int i=0;i<curLen;i++) addBack(curPath[i]);
  for(int i=0;i<r1;i++) remFront();
  for(int i=0;i<r2;i++) remBack();
  foundLen=len; memcpy(foundPath,buf+head,len*sizeof(int));
  nodes=0; nodeLimit=budget;
  dfsTip();
  return foundLen;
}

/* window move: remove curPath[i..j], reconnect with a grown chain */
static int winMove(int i,int j,long budget,int chainMax){
  clearState();
  gA=i;                       /* A = curPath[0..i-1] */
  for(int t=0;t<gA;t++) addBack(curPath[t]);
  gBstart=j+1; gBlen=curLen-j-1;
  for(int t=0;t<gBlen;t++) addState(curPath[gBstart+t]);
  gBtip=curPath[gBstart];
  gBdeg=(gBlen>1)?1:0;
  gChainMax=chainMax;
  foundLen=0;
  nodes=0; nodeLimit=budget;
  dfsWin();
  for(int t=0;t<gBlen;t++) remState(curPath[gBstart+t]);
  return foundLen;
}

int main(int argc,char**argv){
  double tlimit = (argc>1)? atof(argv[1]) : 10.0;
  if(argc>2) rngs = (unsigned)strtoul(argv[2],0,10)*2654435761u + 12345u;
  if(argc>3) heur = atoi(argv[3]);
  if(argc>4) outfile = argv[4];
  long budget = (argc>5)? atol(argv[5]) : 200000;
  if(argc>6) loadFile(argv[6]);
  int maxCut=12, maxWin=6, slack=6;
  if(argc>7) maxCut=atoi(argv[7]);
  if(argc>8) maxWin=atoi(argv[8]);
  if(argc>9) slack=atoi(argv[9]);
  buildNbrs();
  t0=clock();
  if(curLen==0){
    clearState(); addBack((int)(rnd()%NV));
    foundLen=1; memcpy(foundPath,buf+head,sizeof(int));
    nodes=0; nodeLimit=budget*3; dfsTip();
    curLen=foundLen; memcpy(curPath,foundPath,foundLen*sizeof(int));
  }
  bestLen=curLen; memcpy(bestPath,curPath,curLen*sizeof(int));
  savePath(outfile,bestPath,bestLen);
  long noImp=0;
  while(1){
    if((double)(clock()-t0)/CLOCKS_PER_SEC>tlimit) break;
    if(noImp>30000){
      clearState(); addBack((int)(rnd()%NV));
      foundLen=1; memcpy(foundPath,buf+head,sizeof(int));
      nodes=0; nodeLimit=budget*3; dfsTip();
      noImp=0;
      if(foundLen>=curLen){ curLen=foundLen; memcpy(curPath,foundPath,foundLen*sizeof(int)); }
      continue;
    }
    int mv = (curLen>=5)? (rnd()&1) : 0;
    if(mv==0){
      int r=1+(int)(rnd()%(unsigned)maxCut);
      int r1=0,r2=0;
      if(rnd()&1) r1=r; else r2=r;
      if(r1>curLen-1) r1=curLen-1;
      if(r2>curLen-1) r2=curLen-1;
      tipMove(r1,r2,budget);
    } else {
      int wl=1+(int)(rnd()%(unsigned)maxWin);
      int i=1+(int)(rnd()%(unsigned)(curLen-2));
      int j=i+wl-1;
      if(j>curLen-2) j=curLen-2;
      winMove(i,j,budget,wl+slack);
    }
    if(foundLen<=0){ noImp++; iter++; continue; }
    noteSolution();
    if(foundLen>=curLen){
      if(foundLen>curLen) noImp=0; else noImp++;
      curLen=foundLen; memcpy(curPath,foundPath,foundLen*sizeof(int));
    } else {
      noImp++;
      if((rnd()%100)<8){ curLen=foundLen; memcpy(curPath,foundPath,foundLen*sizeof(int)); }
    }
    iter++;
  }
  fprintf(stderr,"done iters=%ld best=%d\n",iter,bestLen);
  savePath(outfile,bestPath,bestLen);
  return 0;
}
