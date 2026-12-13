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
static int best[N], bestlen=0;
static unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long xr(){rngstate^=rngstate<<13;rngstate^=rngstate>>7;rngstate^=rngstate<<17;return rngstate;}
static inline int rnd(int n){return (int)(xr()%(unsigned long long)n);}

static inline int idx(int x,int y,int z){return (z*NY+y)*NX+x;}

void build(){
  int x,y,z,d;
  for(z=0;z<NZ;z++)for(y=0;y<NY;y++)for(x=0;x<NX;x++){
    int v=idx(x,y,z),k=0;
    int dx[6]={1,-1,0,0,0,0},dy[6]={0,0,1,-1,0,0},dz[6]={0,0,0,0,1,-1};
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
static inline void addHead(int v){
  memmove(path+1,path,plen*sizeof(int)); plen++;
  path[0]=v; inpath[v]=1;
  for(int i=0;i<plen;i++) pos[path[i]]=i;
  for(int i=0;i<6;i++) cnt[nb[v][i]]++;
}
static inline void remHead(){
  int v=path[0]; inpath[v]=0; plen--;
  memmove(path,path+1,plen*sizeof(int));
  for(int i=0;i<plen;i++) pos[path[i]]=i;
  for(int i=0;i<6;i++) cnt[nb[v][i]]--;
}
static void insertAt(int i,int v){ /* insert v so that it becomes path[i], between i-1 and i */
  memmove(path+i+1,path+i,(plen-i)*sizeof(int)); plen++;
  path[i]=v; inpath[v]=1;
  for(int j=i;j<plen;j++) pos[path[j]]=j;
  for(int k=0;k<6;k++) cnt[nb[v][k]]++;
}
static void reversePath(){
  for(int i=0;i<plen/2;i++){int t=path[i];path[i]=path[plen-1-i];path[plen-1-i]=t;}
  for(int i=0;i<plen;i++) pos[path[i]]=i;
}

static int cands[8];
/* grow tail greedily; mode 0 = random, 1 = warnsdorff (min free neighbors) */
static void growTail(int mode){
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
    addTail(pick);
  }
}
static void growHead(int mode){
  while(plen<N){
    int v=path[0], nc=0;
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
    addHead(pick);
  }
}
/* insertion moves: vertex not in path adjacent to exactly 2 path vertices that are consecutive */
static int tryInsertions(){
  int improved=0;
  int again=1;
  while(again && plen<N){
    again=0;
    for(int v=0;v<N;v++){
      if(inpath[v]||cnt[v]!=2) continue;
      int a=-1,b=-1;
      for(int k=0;k<6;k++){int w=nb[v][k]; if(inpath[w]){ if(a<0)a=w; else b=w; }}
      if(a<0||b<0) continue;
      int pa=pos[a],pb=pos[b];
      if(pa>pb){int t=pa;pa=pb;pb=t;}
      if(pb-pa==1){
        insertAt(pb,v);
        improved=1; again=1;
        break;
      }
    }
  }
  return improved;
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
    fprintf(stderr,"best %d\n",bestlen);
  }
}
int main(int argc,char**argv){
  build();
  double tl = (argc>1)?atof(argv[1]):10.0;
  if(argc>2) rngstate = strtoull(argv[2],0,10)*2654435761ULL+12345;
  clock_t t0=clock();
  long iters=0;
  while(1){
    iters++;
    if((iters&255)==0){
      double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
      if(el>tl) break;
    }
    /* full restart build */
    plen=0; memset(inpath,0,sizeof(inpath)); memset(cnt,0,sizeof(cnt));
    int start=rnd(N);
    addTail(start);
    growTail(rnd(2)); growHead(rnd(2));
    tryInsertions();
    int curlen=plen;
    /* ILS */
    int stag=0;
    while(stag<400){
      int savedplen=plen;
      /* kick: remove random suffix from a random end */
      int r=rnd(100);
      int cut;
      if(r<50) cut=1+rnd(6);
      else if(r<85) cut=1+rnd(25);
      else cut=1+rnd(80);
      if(rnd(2)) reversePath();
      if(cut>=plen-1) cut=plen-1;
      for(int i=0;i<cut;i++) remTail();
      growTail(rnd(2)); growHead(rnd(2));
      tryInsertions();
      if(plen>=curlen){ curlen=plen; stag=0; }
      else { stag++; if(rnd(100)<70){ /* revert: rebuild from best? too costly; just keep */ } }
      if(plen>bestlen) saveBest();
    }
    if(plen>bestlen) saveBest();
  }
  fprintf(stderr,"final best %d iters %ld\n",bestlen,iters);
  saveBest();
  return 0;
}
