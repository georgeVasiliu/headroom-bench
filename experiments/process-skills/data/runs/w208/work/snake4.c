#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)

static int nb[N][6];
static int path[N], inpath[N], cnt[N], plen;
static int tmp[N];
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
  path[plen]=v; plen++; inpath[v]=1;
  for(int i=0;i<6;i++) cnt[nb[v][i]]++;
}
static inline void remTail(){
  int v=path[plen-1]; plen--; inpath[v]=0;
  for(int i=0;i<6;i++) cnt[nb[v][i]]--;
}
static void reversePath(){
  for(int i=0;i<plen/2;i++){int t=path[i];path[i]=path[plen-1-i];path[plen-1-i]=t;}
}
static void clearPath(){
  for(int i=0;i<plen;i++){int v=path[i]; inpath[v]=0; for(int k=0;k<6;k++) cnt[nb[v][k]]--;}
  plen=0;
}
/* keep the sub-path path[a..b] (inclusive) */
static void keepSeg(int a,int b){
  int m=b-a+1;
  memcpy(tmp,path+a,m*sizeof(int));
  clearPath();
  for(int i=0;i<m;i++) addTail(tmp[i]);
}
static int snap[N]; static int snap_plen;
static void saveSnapshot(){ memcpy(snap,path,plen*sizeof(int)); snap_plen=plen; }
static void restoreSnapshot(){
  clearPath();
  for(int i=0;i<snap_plen;i++) addTail(snap[i]);
}
static int validPath(int*P,int m){
  static int pp[N];
  for(int i=0;i<N;i++) pp[i]=-1;
  for(int i=0;i<m;i++) pp[P[i]]=i;
  for(int i=0;i<m;i++){
    if(i+1<m){ int ok=0; for(int k=0;k<6;k++) if(nb[P[i]][k]==P[i+1]) ok=1; if(!ok) return 0; }
    for(int k=0;k<6;k++){ int j=pp[nb[P[i]][k]]; if(j>=0 && (j>i+1 || j<i-1)) return 0; }
  }
  return 1;
}
static void saveBest(){
  if(plen>bestlen){
    if(!validPath(path,plen)){ fprintf(stderr,"INVALID internal path len %d\n",plen); exit(1); }
    bestlen=plen; memcpy(best,path,plen*sizeof(int));
    FILE*f=fopen("/work/best.txt","w");
    for(int i=0;i<plen;i++){
      int v=best[i]; int x=v%NX; int y=(v/NX)%NY; int z=v/(NX*NY);
      fprintf(f,"%d %d %d\n",x,y,z);
    }
    fclose(f);
  }
}
static void loadBest(){
  FILE*f=fopen("/work/best.txt","r");
  if(!f) return;
  int x,y,z,n=0;
  while(n<N && fscanf(f,"%d %d %d",&x,&y,&z)==3){ best[n++]=idx(x,y,z); }
  fclose(f);
  if(n>0 && validPath(best,n)){ bestlen=n; fprintf(stderr,"loaded best %d\n",bestlen); }
  else bestlen=0;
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
    else if(mode==1){
      int bs=1<<30,bi=0;
      for(int i=0;i<nc;i++){
        int u=cands[i],f=0;
        for(int k=0;k<6;k++){int w=nb[u][k]; if(!inpath[w]&&w!=v&&cnt[w]<=1) f++;}
        if(f<bs){bs=f;bi=i;}
      }
      pick=cands[bi];
    } else {
      int bs=-1,bi=0;
      for(int i=0;i<nc;i++){
        int u=cands[i],f=0;
        for(int k=0;k<6;k++){int w=nb[u][k]; if(!inpath[w]&&w!=v&&cnt[w]<=1) f++;}
        if(f>bs){bs=f;bi=i;}
      }
      pick=cands[bi];
    }
    addTail(pick); added++;
  }
  return added;
}
/* DFS regrowth with node budget, from current tail */
static int dnodes,dlimit,dbest,plen0,dext[N];
static void dfs(void){
  if(plen-plen0>dbest){ dbest=plen-plen0; memcpy(dext,path+plen0,dbest*sizeof(int)); }
  if(dnodes>=dlimit) return;
  dnodes++;
  int v=path[plen-1], nc=0;
  int lc[6],fv[6];
  for(int i=0;i<6;i++){
    int u=nb[v][i];
    if(!inpath[u] && cnt[u]==1){
      int f=0;
      for(int k=0;k<6;k++){int w=nb[u][k]; if(!inpath[w]&&w!=v&&cnt[w]<=1) f++;}
      int j=nc++;
      while(j>0 && fv[j-1]>f){ lc[j]=lc[j-1]; fv[j]=fv[j-1]; j--; }
      lc[j]=u; fv[j]=f;
    }
  }
  for(int i=0;i<nc;i++){
    addTail(lc[i]);
    dfs();
    remTail();
    if(dnodes>=dlimit) return;
  }
}
static void dfsGrow(int limit){
  plen0=plen; dnodes=0; dlimit=limit; dbest=0;
  dfs();
  for(int i=0;i<dbest;i++) addTail(dext[i]);
}
static void improve(int mode,int dfslim){
  for(int it=0;it<2000;it++){
    int ch=0;
    ch+=growOnce(mode);
    reversePath(); ch+=growOnce(mode);
    if(ch) continue;
    if(dfslim>0){
      int b=plen; dfsGrow(dfslim); if(plen>b) continue;
      reversePath(); b=plen; dfsGrow(dfslim); if(plen>b) continue;
    }
    break;
  }
}
static clock_t T0; static double TL;
static inline int timeup(){ return (double)(clock()-T0)/CLOCKS_PER_SEC > TL; }
int main(int argc,char**argv){
  build();
  TL=(argc>1)?atof(argv[1]):10.0;
  if(argc>2) rngstate=strtoull(argv[2],0,10)*2654435761ULL+12345;
  int staglimit=(argc>3)?atoi(argv[3]):2000;
  int dfslim=(argc>4)?atoi(argv[4]):0;
  loadBest();
  T0=clock();
  long iters=0,kicks=0;
  while(!timeup()){
    iters++;
    clearPath();
    addTail(rnd(N));
    improve(rnd(3),dfslim);
    int curlen=plen;
    if(plen>bestlen) saveBest();
    int stag=0;
    while(stag<staglimit){
      if((++kicks&31)==0 && timeup()) break;
      saveSnapshot();
      int r=rnd(100);
      if(r<35){ /* cut suffix */
        int cut=1+rnd(8);
        if(cut>=plen) cut=plen-1;
        for(int i=0;i<cut;i++) remTail();
      } else if(r<70){ /* keep middle segment */
        int i=rnd(plen), j=rnd(plen);
        if(i>j){int t=i;i=j;j=t;}
        keepSeg(i,j);
      } else if(r<85){ /* cut from both ends */
        int c1=rnd(plen/3+1), c2=rnd(plen/3+1);
        if(c1+c2>=plen-1){ c1=plen/4; c2=plen/4; }
        int m=plen-c2;
        keepSeg(c1,m-1);
      } else { /* restart from best */
        clearPath();
        if(bestlen>0 && rnd(2)){ for(int i=0;i<bestlen;i++) addTail(best[i]); }
        else addTail(rnd(N));
        int cut=rnd(plen/2+1);
        if(cut>=plen) cut=plen-1;
        for(int i=0;i<cut;i++) remTail();
      }
      improve(rnd(3),dfslim);
      if(plen>curlen){ curlen=plen; stag=0; if(plen>bestlen) saveBest(); }
      else {
        if(plen==curlen) stag++;
        else if(rnd(100)<10){ curlen=plen; stag++; }
        else { restoreSnapshot(); stag++; }
      }
    }
  }
  fprintf(stderr,"final best %d iters %ld kicks %ld\n",bestlen,iters,kicks);
  saveBest();
  return 0;
}
