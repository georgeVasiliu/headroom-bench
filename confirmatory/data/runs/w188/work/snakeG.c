#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

int NX,NY,NZ,NV;
int *nb;           /* nb[v*6+i] */
int *cnt;
char *inpath;
int *path, plen;
int *best, bestlen;
long long nodes, budget;
int freeCount;
int Kmax;
double pFresh;
const char*outf;

static inline int vid(int x,int y,int z){return (x*NY+y)*NZ+z;}

unsigned long long rngstate = 88172645463325252ULL;
static inline unsigned long long rnd(){ rngstate ^= rngstate<<13; rngstate ^= rngstate>>7; rngstate ^= rngstate<<17; return rngstate; }

static inline void addv(int v){
  if(cnt[v]==0) freeCount--;
  inpath[v]=1; path[plen++]=v;
  for(int i=0;i<6;i++){int u=nb[v*6+i]; if(u==v) continue; if(cnt[u]==0) freeCount--; cnt[u]++;}
}
static inline void remv(int v){
  plen--; inpath[v]=0;
  for(int i=0;i<6;i++){int u=nb[v*6+i]; if(u==v) continue; cnt[u]--; if(cnt[u]==0) freeCount++;}
  if(cnt[v]==0) freeCount++;
}

static void save(void){
  FILE*f=fopen(outf,"w");
  for(int i=0;i<bestlen;i++){
    int v=best[i]; int z=v%NZ; int t=v/NZ; int y=t%NY; int x=t/NY;
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
}

static void load(int*arr,int len){
  plen=0; memset(cnt,0,sizeof(int)*NV); memset(inpath,0,NV); freeCount=NV;
  for(int i=0;i<len;i++) addv(arr[i]);
}

static inline int fcount(int w){
  int c=0;
  for(int i=0;i<6;i++){int u=nb[w*6+i]; if(u==w) continue; if(!inpath[u]&&cnt[u]==0) c++;}
  return c;
}

void dfs(int e){
  if(nodes>=budget) return;
  nodes++;
  if(plen>bestlen){bestlen=plen; memcpy(best,path,sizeof(int)*plen); save();}
  if(plen+freeCount<=bestlen) return;
  int cand[6], sc[6], k=0;
  for(int i=0;i<6;i++){int w=nb[e*6+i]; if(!inpath[w]&&cnt[w]==1){cand[k]=w; sc[k]=0; k++;}}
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
  double tlimit = atof(argv[1]);
  NX=atoi(argv[2]); NY=atoi(argv[3]); NZ=atoi(argv[4]);
  budget = atoll(argv[5]);
  Kmax = atoi(argv[6]);
  pFresh = atof(argv[7]);
  rngstate = (unsigned long long)atoll(argv[8])*2654435761ULL+12345;
  outf = argv[9];
  NV=NX*NY*NZ;
  nb=malloc(sizeof(int)*6*NV); cnt=calloc(NV,sizeof(int)); inpath=calloc(NV,1);
  path=malloc(sizeof(int)*NV); best=malloc(sizeof(int)*NV); bestlen=0;
  int kk[6];
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=vid(x,y,z),k=0;
    if(NX>1){nb[v*6+k++]=vid((x+1)%NX,y,z); nb[v*6+k++]=vid((x+NX-1)%NX,y,z);}
    if(NY>1){nb[v*6+k++]=vid(x,(y+1)%NY,z); nb[v*6+k++]=vid(x,(y+NY-1)%NY,z);}
    if(NZ>1){nb[v*6+k++]=vid(x,y,(z+1)%NZ); nb[v*6+k++]=vid(x,y,(z+NZ-1)%NZ);}
    while(k<6) nb[v*6+k++]=v; /* unused self (never a candidate since inpath) */
  }
  (void)kk;
  { /* load initial best from file if exists */
    FILE*fi=fopen(argv[10],"r");
    if(fi){int x,y,z;
      while(fscanf(fi,"%d %d %d",&x,&y,&z)==3){ if(bestlen<NV) best[bestlen++]=vid(x,y,z); }
      fclose(fi);
      fprintf(stderr,"loaded %d\n",bestlen);
    }
  }
  clock_t t0=clock();
  long long iters=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit){
    double r = (double)(rnd()%(1u<<20))/(double)(1u<<20);
    if(bestlen<5 || r < pFresh){
      load(best,0);
      addv((int)(rnd()%(unsigned)NV));
    } else {
      int k2 = 1 + (int)(rnd()%(unsigned)Kmax);
      int keep = bestlen - k2; if(keep<1) keep=1;
      load(best,keep);
    }
    nodes=0;
    dfs(path[plen-1]);
    iters++;
  }
  fprintf(stderr,"best=%d iters=%lld time=%.2f\n",bestlen,iters,(double)(clock()-t0)/CLOCKS_PER_SEC);
  return 0;
}
