#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)

static int nb[N][6];
static int path[N], inpath[N], cnt[N], pos[N], plen;
static int snap_path[N], snap_plen;
static int best[N], bestlen=0;
static unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long xr(){rngstate^=rngstate<<13;rngstate^=rngstate>>7;rngstate^=rngstate<<17;return rngstate;}
static inline int rnd(int n){return (int)(xr()%(unsigned long long)n);}
static inline int idx(int x,int y,int z){return (z*NY+y)*NX+x;}

static void build(){
  int x,y,z,d;
  int dx[6]={1,-1,0,0,0,0},dy[6]={0,0,1,-1,0,0},dz[6]={0,0,0,0,1,-1};
  for(z=0;z<NZ;z++)for(y=0;y<NY;y++)for(x=0;x<NX;x++){
    int v=idx(x,y,z),k=0;
    for(d=0;d<6;d++){
      int xx=(x+dx[d]+NX)%NX, yy=(y+dy[d]+NY)%NY, zz=(z+dz[d]+NZ)%NZ;
      nb[v][k++]=idx(xx,yy,zz);
    }
  }
}
static inline void addTail(int v){
  path[plen]=v; pos[v]=plen; plen++; inpath[v]=1;
  for(int i=0;i<6;i++) cnt[nb[v][i]]++;
}
static inline void remTail(){
  int v=path[plen-1]; plen--; inpath[v]=0;
  for(int i=0;i<6;i++) cnt[nb[v][i]]--;
}
static void insertAt(int i,int v){
  memmove(path+i+1,path+i,(plen-i)*sizeof(int)); plen++;
  path[i]=v; inpath[v]=1;
  for(int j=i;j<plen;j++) pos[path[j]]=j;
  for(int k=0;k<6;k++) cnt[nb[v][k]]++;
}
static void reversePath(){
  for(int i=0;i<plen/2;i++){int t=path[i];path[i]=path[plen-1-i];path[plen-1-i]=t;}
  for(int i=0;i<plen;i++) pos[path[i]]=i;
}
static void clearPath(){
  for(int i=0;i<plen;i++){int v=path[i]; inpath[v]=0; for(int k=0;k<6;k++) cnt[nb[v][k]]--;}
  plen=0;
}
static void saveSnapshot(){ memcpy(snap_path,path,plen*sizeof(int)); snap_plen=plen; }
static void restoreSnapshot(){
  for(int i=0;i<plen;i++){int v=path[i]; inpath[v]=0; for(int k=0;k<6;k++) cnt[nb[v][k]]--;}
  plen=snap_plen;
  for(int i=0;i<plen;i++){int v=snap_path[i]; path[i]=v; inpath[v]=1; pos[v]=i; for(int k=0;k<6;k++) cnt[nb[v][k]]++;}
}
static void saveBest(){
  if(plen>bestlen){
    bestlen=plen; memcpy(best,path,plen*sizeof(int));
    FILE*f=fopen("/work/best.txt","w");
    for(int i=0;i<plen;i++){
      int v=best[i]; int x=v%NX; int y=(v/NX)%NY; int z=v/(NX*NY);
      fprintf(f,"%d %d %d\n",x,y,z);
    }
    fclose(f);
  }
}
static int cands[8];
static int growOnce(int mode){
  int added=0;
  while(plen<N){
    int v=path[plen-1], nc=0;
    for(int i=0;i<6;i++){
      int u=nb[v][i];
      if(!inpath[u] && cnt[u]==1) cands[nc++]=u;
    }
    if(!nc) break;
    int pick;
    if(mode==0) pick=cands[rnd(nc)];
    else{
      int bs=1<<30,bi=0;
      for(int i=0;i<nc;i++){
        int u=cands[i],f=0;
        for(int k=0;k<6;k++){int w=nb[u][k]; if(!inpath[w]&&w!=v&&cnt[w]<=1) f++;}
        if(f<bs){bs=f;bi=i;}
      }
      pick=cands[bi];
    }
    addTail(pick); added++;
  }
  return added;
}
static int doInsertions(){
  int total=0, again=1;
  while(again && plen<N){
    again=0;
    for(int v=0;v<N;v++){
      if(inpath[v]||cnt[v]!=2) continue;
      int a=-1,b=-1;
      for(int k=0;k<6;k++){int w=nb[v][k]; if(inpath[w]){ if(a<0)a=w; else b=w; }}
      if(b<0) continue;
      int pa=pos[a],pb=pos[b];
      if(pa>pb){int t=pa;pa=pb;pb=t;}
      if(pb-pa==1){ insertAt(pb,v); total++; again=1; break; }
    }
  }
  return total;
}
static void improve(int mode){
  for(int it=0;it<10000;it++){
    int ch=growOnce(mode);
    reversePath(); ch+=growOnce(mode);
    int ins=doInsertions();
    if(ins) ch++;
    if(!ch) break;
  }
}
static clock_t T0; static double TL;
static inline int timeup(){ return (double)(clock()-T0)/CLOCKS_PER_SEC > TL; }
int main(int argc,char**argv){
  build();
  TL=(argc>1)?atof(argv[1]):10.0;
  if(argc>2) rngstate=strtoull(argv[2],0,10)*2654435761ULL+12345;
  int staglimit=(argc>3)?atoi(argv[3]):300;
  T0=clock();
  long iters=0,kicks=0;
  while(!timeup()){
    iters++;
    clearPath();
    addTail(rnd(N));
    improve(rnd(2));
    int curlen=plen;
    if(plen>bestlen) saveBest();
    int stag=0;
    while(stag<staglimit){
      if((++kicks&63)==0 && timeup()) break;
      saveSnapshot();
      int r=rnd(100), cut;
      if(r<55) cut=1+rnd(5);
      else if(r<85) cut=1+rnd(20);
      else cut=1+rnd(60);
      if(rnd(2)) reversePath();
      if(cut>=plen) cut=plen-1;
      for(int i=0;i<cut;i++) remTail();
      improve(rnd(2));
      if(plen>curlen){ curlen=plen; stag=0; if(plen>bestlen) saveBest(); }
      else {
        if(plen==curlen) stag++;
        else if(rnd(100)<8){ curlen=plen; stag++; }
        else { restoreSnapshot(); stag++; }
      }
    }
  }
  fprintf(stderr,"final best %d iters %ld kicks %ld\n",bestlen,iters,kicks);
  saveBest();
  return 0;
}
