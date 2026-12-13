#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define NV (NX*NY*NZ)

int nb[NV][6];
int cnt[NV];
char inpath[NV];
int path[NV], plen;
int best[NV], bestlen;
long long nodes, budget;
int freeCount;
int gate;
int q[NV], seen[NV], stamp;
int Kmax;
double pFresh;

static inline int vid(int x,int y,int z){return (x*NY+y)*NZ+z;}

unsigned long long rngstate = 88172645463325252ULL;
static inline unsigned long long rnd(){ rngstate ^= rngstate<<13; rngstate ^= rngstate>>7; rngstate ^= rngstate<<17; return rngstate; }

static inline void addv(int v){
  if(cnt[v]==0) freeCount--;
  inpath[v]=1; path[plen++]=v;
  for(int i=0;i<6;i++){int u=nb[v][i]; if(cnt[u]==0) freeCount--; cnt[u]++;}
}
static inline void remv(int v){
  plen--; inpath[v]=0;
  for(int i=0;i<6;i++){int u=nb[v][i]; cnt[u]--; if(cnt[u]==0) freeCount++;}
  if(cnt[v]==0) freeCount++;
}

static void save(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<bestlen;i++){
    int v=best[i]; int z=v%NZ; int t=v/NZ; int y=t%NY; int x=t/NY;
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
}

static void load(int*arr,int len){
  plen=0; memset(cnt,0,sizeof(cnt)); memset(inpath,0,sizeof(inpath)); freeCount=NV;
  for(int i=0;i<len;i++) addv(arr[i]);
}

static inline int fcount(int w){
  int c=0;
  for(int i=0;i<6;i++){int u=nb[w][i]; if(!inpath[u]&&cnt[u]==0) c++;}
  return c;
}

/* upper bound on number of extra vertices that can be appended at end e */
static int boundExt(int e){
  int seeds[40], ns=0, any=0;
  for(int i=0;i<6;i++){int w=nb[e][i]; if(!inpath[w]&&cnt[w]==1){any=1;
      for(int j=0;j<6;j++){int u=nb[w][j]; if(!inpath[u]&&cnt[u]==0){seeds[ns++]=u;}}}}
  if(!any) return 0;
  /* dedupe seeds */
  stamp++;
  int hd=0,tl=0;
  for(int i=0;i<ns;i++){int u=seeds[i]; if(seen[u]!=stamp){seen[u]=stamp; q[tl++]=u;}}
  int rb=0,rw=0;
  while(hd<tl){
    int v=q[hd++];
    if(((v/NZ + (v/NZ)/NY + v%NZ)&1)==0) rb++; else rw++;
    for(int i=0;i<6;i++){int u=nb[v][i]; if(!inpath[u]&&cnt[u]==0&&seen[u]!=stamp){seen[u]=stamp;q[tl++]=u;}}
  }
  int R=rb+rw;
  int p2=2*(rb<rw?rb:rw)+1;
  int m=R<p2?R:p2;
  return 1+m;
}

void dfs(int e){
  if(nodes>=budget) return;
  nodes++;
  if(plen>bestlen){bestlen=plen; memcpy(best,path,sizeof(int)*plen); save("/work/best3.txt");}
  if(plen+freeCount<=bestlen) return;
  if(gate && plen>=gate){
    if(plen+boundExt(e)<=bestlen) return;
  }
  int cand[6], sc[6], k=0;
  for(int i=0;i<6;i++){int w=nb[e][i]; if(!inpath[w]&&cnt[w]==1){cand[k]=w; sc[k]=0; k++;}}
  if(k==0) return;
  if(k>1){
    for(int i=0;i<k;i++) sc[i]=fcount(cand[i]);
    for(int i=k-1;i>0;i--) for(int j=0;j<i;j++){
      if(sc[j]>sc[j+1] || (sc[j]==sc[j+1] && (rnd()&1))){
        int t=sc[j];sc[j]=sc[j+1];sc[j+1]=t; t=cand[j];cand[j]=cand[j+1];cand[j+1]=t;
      }
    }
  }
  for(int i=0;i<k;i++){
    int w=cand[i];
    addv(w);
    dfs(w);
    remv(w);
    if(nodes>=budget) return;
  }
}

int main(int argc,char**argv){
  double tlimit = argc>1? atof(argv[1]) : 10.0;
  budget = argc>2? atoll(argv[2]) : 5000;
  gate = argc>3? atoi(argv[3]) : 0;
  Kmax = argc>4? atoi(argv[4]) : 15;
  pFresh = argc>5? atof(argv[5]) : 1.0;
  if(argc>6) rngstate = (unsigned long long)atoll(argv[6])*2654435761ULL+12345;
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=vid(x,y,z), k=0;
    nb[v][k++]=vid((x+1)%NX,y,z); nb[v][k++]=vid((x+NX-1)%NX,y,z);
    nb[v][k++]=vid(x,(y+1)%NY,z); nb[v][k++]=vid(x,(y+NY-1)%NY,z);
    nb[v][k++]=vid(x,y,(z+1)%NZ); nb[v][k++]=vid(x,y,(z+NZ-1)%NZ);
  }
  bestlen=0;
  clock_t t0=clock();
  long long iters=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit){
    double r = (double)(rnd()%(1u<<20))/(double)(1u<<20);
    if(bestlen==0 || r < pFresh){
      load(best,0);
      addv((int)(rnd()%(unsigned)NV));
    } else {
      int kk = 1 + (int)(rnd()%(unsigned)Kmax);
      int keep = bestlen - kk;
      if(keep<1) keep=1;
      load(best,keep);
    }
    nodes=0;
    dfs(path[plen-1]);
    iters++;
  }
  fprintf(stderr,"best=%d iters=%lld time=%.2f gate=%d B=%lld p=%.2f\n",bestlen,iters,(double)(clock()-t0)/CLOCKS_PER_SEC,gate,budget,pFresh);
  return 0;
}
