#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <unistd.h>

#define NX 7
#define NY 8
#define NZ 9
#define NV (NX*NY*NZ)
#define HALF NV

static int adj[NV][6];
static int cnt[NV], inpath[NV];
static int buf[2*NV];
static int head, plen;
static int bpath[NV], blen=0;
static unsigned long long rngs=88172645463325252ULL;
static inline unsigned long long rnd(){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return rngs;}
static inline int rndi(int n){ return (int)(rnd()%(unsigned long long)n);}
static inline int vid(int x,int y,int z){ return (x*NY+y)*NZ+z; }
#define P(i) buf[head+(i)]

static long budget;

void build(void){
  int nb[6][3]={{1,0,0},{-1,0,0},{0,1,0},{0,-1,0},{0,0,1},{0,0,-1}};
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=vid(x,y,z);
    for(int k=0;k<6;k++){
      int a=(x+nb[k][0]+NX)%NX, b=(y+nb[k][1]+NY)%NY, c=(z+nb[k][2]+NZ)%NZ;
      adj[v][k]=vid(a,b,c);
    }
  }
}
static inline void addfront(int v){ buf[--head]=v; plen++; inpath[v]=1; for(int k=0;k<6;k++) cnt[adj[v][k]]++; }
static inline void addback(int v){ buf[head+plen++]=v; inpath[v]=1; for(int k=0;k<6;k++) cnt[adj[v][k]]++; }
static inline void rmfront(void){ int v=buf[head++]; plen--; inpath[v]=0; for(int k=0;k<6;k++) cnt[adj[v][k]]--; }
static inline void rmback(void){ int v=buf[head+ --plen]; inpath[v]=0; for(int k=0;k<6;k++) cnt[adj[v][k]]--; }

static inline int cands(int e,int *out){
  int n=0;
  for(int k=0;k<6;k++){ int w=adj[e][k]; if(!inpath[w] && cnt[w]==1) out[n++]=w; }
  return n;
}
static inline int lookahead(int w){
  inpath[w]=1; for(int k=0;k<6;k++) cnt[adj[w][k]]++;
  int n=0;
  for(int k=0;k<6;k++){ int u=adj[w][k]; if(!inpath[u] && cnt[u]==1) n++; }
  inpath[w]=0; for(int k=0;k<6;k++) cnt[adj[w][k]]--;
  return n;
}

void savebest(void){
  memcpy(bpath,buf+head,sizeof(int)*plen); blen=plen;
  FILE*f=fopen("best.txt","w");
  for(int i=0;i<blen;i++){
    int v=bpath[i]; int z=v%NZ; int y=(v/NZ)%NY; int x=v/(NZ*NY);
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
}

void loadbest(void){
  head=HALF;
  memcpy(buf+head,bpath,sizeof(int)*blen); plen=blen;
  for(int v=0;v<NV;v++){cnt[v]=0;inpath[v]=0;}
  for(int i=0;i<plen;i++){ int v=buf[head+i]; inpath[v]=1; for(int k=0;k<6;k++) cnt[adj[v][k]]++; }
}

/* DFS extending both ends; returns when budget exhausted */
void dfs(void){
  if(plen>blen) savebest();
  if(budget<=0) return;
  if(plen+budget<=blen) { budget=0; return; }
  budget--;
  int ca[6],cb[6]; int na,nb;
  na=cands(P(0),ca); nb=cands(P(plen-1),cb);
  if(!na&&!nb) return;
  int mv[12], mf[12], nm=0;
  for(int i=0;i<na;i++){ mv[nm]=ca[i]; mf[nm]=1; nm++; }
  for(int i=0;i<nb;i++){ mv[nm]=cb[i]; mf[nm]=0; nm++; }
  /* order by lookahead ascending with random tie-break: insertion sort with rand key */
  int key[12];
  for(int i=0;i<nm;i++){ key[i]=lookahead(mv[i])*100 + rndi(100); }
  for(int i=1;i<nm;i++){
    int kk=key[i], vv=mv[i], ff=mf[i], j=i-1;
    while(j>=0 && key[j]>kk){ key[j+1]=key[j]; mv[j+1]=mv[j]; mf[j+1]=mf[j]; j--; }
    key[j+1]=kk; mv[j+1]=vv; mf[j+1]=ff;
  }
  for(int i=0;i<nm;i++){
    if(budget<=0) return;
    if(mf[i]) addfront(mv[i]); else addback(mv[i]);
    dfs();
    if(mf[i]) rmfront(); else rmback();
  }
}

int main(int argc,char**argv){
  double tmax = argc>1?atof(argv[1]):10.0;
  long B = argc>2?atol(argv[2]):20000;
  int maxdrop = argc>3?atoi(argv[3]):40;
  rngs ^= (unsigned long long)time(NULL)*2654435761ULL ^ ((unsigned long long)getpid()<<17);
  build();
  clock_t t0=clock();
  head=HALF; plen=0;
  memset(cnt,0,sizeof cnt); memset(inpath,0,sizeof inpath);
  if(argc>4){
    FILE*f=fopen(argv[4],"r"); int x,y,z;
    while(fscanf(f,"%d %d %d",&x,&y,&z)==3){ bpath[blen++]=vid(x,y,z); }
    fclose(f);
    loadbest(); blen=blen; savebest();
  } else {
  addback(rndi(NV));
  budget=100000; dfs();
  }
  long iters=0; int fails=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < tmax){
    iters++;
    loadbest();
    if(fails>200){ /* restart */
      head=HALF; plen=0;
      for(int v=0;v<NV;v++){cnt[v]=0;inpath[v]=0;}
      addback(rndi(NV));
      budget=100000; dfs();
      fails=0; continue;
    }
    int t = 1+rndi(maxdrop);
    if(t>=plen) t=plen-1;
    int f = rndi(2);
    for(int i=0;i<t;i++){ if(f) rmfront(); else rmback(); }
    budget=B;
    int before=blen;
    dfs();
    if(blen==before) fails++; else fails=0;
  }
  printf("blen=%d iters=%ld\n",blen,iters);
  return 0;
}
