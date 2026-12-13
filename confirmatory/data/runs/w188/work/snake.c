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
int mode;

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

static void save(void){
  FILE*f=fopen("/work/best.txt","w");
  for(int i=0;i<bestlen;i++){
    int v=best[i]; int z=v%NZ; int t=v/NZ; int y=t%NY; int x=t/NY;
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
}

/* free-neighbour count of w */
static inline int fcount(int w){
  int c=0;
  for(int i=0;i<6;i++){int u=nb[w][i]; if(!inpath[u]&&cnt[u]==0) c++;}
  return c;
}

void dfs(int e){
  if(nodes>=budget) return;
  nodes++;
  if(plen>bestlen){bestlen=plen; memcpy(best,path,sizeof(int)*plen); save();}
  if(plen+freeCount<=bestlen) return;
  int cand[6], sc[6], k=0;
  for(int i=0;i<6;i++){int w=nb[e][i]; if(!inpath[w]&&cnt[w]==1){cand[k]=w; sc[k]=0; k++;}}
  if(k==0) return;
  if(k>1){
    if(mode==0){
      for(int i=k-1;i>0;i--){int j=(int)(rnd()%(unsigned)(i+1)); int t=cand[i];cand[i]=cand[j];cand[j]=t;}
    } else {
      for(int i=0;i<k;i++) sc[i]=fcount(cand[i]);
      if(mode==2) for(int i=0;i<k;i++) sc[i]=-sc[i];
      /* insertion sort by sc, random tiebreak */
      for(int i=k-1;i>0;i--) for(int j=0;j<i;j++){
        if(sc[j]>sc[j+1] || (sc[j]==sc[j+1] && (rnd()&1))){
          int t=sc[j];sc[j]=sc[j+1];sc[j+1]=t; t=cand[j];cand[j]=cand[j+1];cand[j+1]=t;
        }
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
  long long B = argc>2? atoll(argv[2]) : 2000;
  mode = argc>3? atoi(argv[3]) : 0;
  if(argc>4) rngstate = (unsigned long long)atoll(argv[4])*2654435761ULL+12345;
  /* build graph */
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=vid(x,y,z), k=0;
    nb[v][k++]=vid((x+1)%NX,y,z); nb[v][k++]=vid((x+NX-1)%NX,y,z);
    nb[v][k++]=vid(x,(y+1)%NY,z); nb[v][k++]=vid(x,(y+NY-1)%NY,z);
    nb[v][k++]=vid(x,y,(z+1)%NZ); nb[v][k++]=vid(x,y,(z+NZ-1)%NZ);
  }
  bestlen=0; budget=B;
  clock_t t0=clock();
  long long restarts=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit){
    plen=0; memset(cnt,0,sizeof(cnt)); memset(inpath,0,sizeof(inpath)); freeCount=NV;
    int s=(int)(rnd()%(unsigned)NV);
    addv(s);
    nodes=0;
    dfs(s);
    restarts++;
    if(bestlen==NV) break;
  }
  fprintf(stderr,"best=%d restarts=%lld time=%.2f\n",bestlen,restarts,(double)(clock()-t0)/CLOCKS_PER_SEC);
  return 0;
}
