#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX DX
#define NY DY
#define NZ DZ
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

/* available-graph component size containing endpoint (vertices u with cnt[u]==0, not inpath, plus endpoint) */
static int vis[N]; static int vismark=0;
static int q[N];
static int compbound(int v){
  vismark++;
  int qh=0,qt=0; q[qt++]=v; vis[v]=vismark; int c=0;
  while(qh<qt){ int u=q[qh++]; c++;
    for(int k=0;k<6;k++){int w=nbr[u][k];
      if(vis[w]==vismark) continue;
      if(inpath[w]) continue;
      if(cnt[w]>1) continue;   /* not usable */
      vis[w]=vismark; q[qt++]=w;
    }
  }
  return c;
}

static int mode; /* 0 = min onward, 1 = max onward, 2 = random */

static void dfs(int prune){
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
  for(int i=0;i<nc;i++)for(int j=i+1;j<nc;j++){
    int sw=0;
    if(mode==0) sw = (sc[j]<sc[i]);
    else if(mode==1) sw = (sc[j]>sc[i]);
    else if(mode==2) sw = (rnd()&1);
    else if(mode==3) { int a=sc[i]*4+(rnd()&3), b=sc[j]*4+(rnd()&3); sw=(b<a); }
    else if(mode==4) { int mn=sc[0]; for(int q=0;q<nc;q++) if(sc[q]<mn) mn=sc[q]; sw = ((sc[j]<=mn+1&&sc[i]>mn+1)); if(sw==0 && sc[i]==sc[j]) sw=(rnd()&1); }
    else sw=(rnd()&1);
    if(sc[j]==sc[i] && mode<3) sw = (rnd()&1);
    if(sw){ int t=cand[i];cand[i]=cand[j];cand[j]=t; t=sc[i];sc[i]=sc[j];sc[j]=t; }
  }
  for(int i=0;i<nc;i++){
    addv(cand[i]);
    if(prune && plen + compbound(cand[i]) - 1 <= best){
      /* cannot beat best from here */
      remv(); continue;
    }
    dfs(prune); remv();
    if(nodes>nodelimit) return;
  }
}

int main(int argc,char**argv){
  double secs = argc>1? atof(argv[1]) : 5.0;
  long long perrun = argc>2? atoll(argv[2]) : 100000;
  mode = argc>3? atoi(argv[3]) : 0;
  int prune = argc>4? atoi(argv[4]) : 0;
  unsigned int seed = argc>5? (unsigned)atoi(argv[5]) : 12345;
  rngstate = seed*2654435761u + 1;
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
    dfs(prune);
    runs++;
  }
  fprintf(stderr,"best=%d nodes=%lld runs=%lld\n",best,nodes,runs);
  {FILE*f=fopen("best.txt","w"); for(int i=0;i<best;i++){int v=bestpath[i];fprintf(f,"%d %d %d\n",v/(NY*NZ),(v/NZ)%NY,v%NZ);} fclose(f);}
  return 0;
}
