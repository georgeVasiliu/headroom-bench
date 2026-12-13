#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)

static int nbr[N][6];
static int path[N], plen;
static unsigned char inpath[N];
static unsigned char cnt[N];
static int best=0, bestpath[N];
static long long nodes=0, nodelimit=0;
static unsigned int rngstate=881726454u;
static inline unsigned int rnd(void){ rngstate^=rngstate<<13; rngstate^=rngstate>>17; rngstate^=rngstate<<5; return rngstate;}

void build(void){
  int d[3]={NX,NY,NZ};
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=(x*NY+y)*NZ+z, k=0;
    int c[3]={x,y,z};
    for(int a=0;a<3;a++){
      int c2[3]; memcpy(c2,c,sizeof c);
      c2[a]=(c[a]+1)%d[a]; nbr[v][k++]=(c2[0]*NY+c2[1])*NZ+c2[2];
      memcpy(c2,c,sizeof c);
      c2[a]=(c[a]+d[a]-1)%d[a]; nbr[v][k++]=(c2[0]*NY+c2[1])*NZ+c2[2];
    }
  }
}

static void savebest(void){
  best=plen; memcpy(bestpath,path,sizeof(int)*plen);
  FILE*f=fopen("best.txt","w");
  for(int i=0;i<plen;i++){int v=bestpath[i];fprintf(f,"%d %d %d\n",v/(NY*NZ),(v/NZ)%NY,v%NZ);}
  fclose(f);
}

static inline void addv(int v){ path[plen++]=v; inpath[v]=1; for(int k=0;k<6;k++) cnt[nbr[v][k]]++; }
static inline void remv(void){ int v=path[--plen]; inpath[v]=0; for(int k=0;k<6;k++) cnt[nbr[v][k]]--; }

static void dfs(void){
  nodes++;
  if(plen>best) savebest();
  if(nodes>nodelimit) return;
  int v=path[plen-1];
  int cand[6], sc[6], nc=0;
  for(int k=0;k<6;k++){int u=nbr[v][k];
    if(!inpath[u]&&cnt[u]==1){
      int s=0;
      for(int j=0;j<6;j++){int w=nbr[u][j]; if(!inpath[w]&&cnt[w]==0&&w!=v) s++;}
      cand[nc]=u; sc[nc]=s; nc++;
    }
  }
  /* sort by score asc, random tie-break */
  for(int i=0;i<nc;i++)for(int j=i+1;j<nc;j++){
    if(sc[j]<sc[i] || (sc[j]==sc[i] && (rnd()&1))){
      int t=cand[i];cand[i]=cand[j];cand[j]=t; t=sc[i];sc[i]=sc[j];sc[j]=t;
    }
  }
  for(int i=0;i<nc;i++){
    addv(cand[i]); dfs(); remv();
    if(nodes>nodelimit) return;
  }
}

int main(int argc,char**argv){
  double secs = argc>1? atof(argv[1]) : 5.0;
  long long perrun = argc>2? atoll(argv[2]) : 100000;
  build();
  clock_t t0=clock();
  long long runs=0;
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>secs) break;
    plen=0; memset(inpath,0,N); memset(cnt,0,N);
    int s=rnd()%N;
    addv(s);
    nodelimit = nodes + perrun;
    dfs();
    runs++;
  }
  fprintf(stderr,"best=%d nodes=%lld runs=%lld\n",best,nodes,runs);
  savebest();
  return 0;
}
