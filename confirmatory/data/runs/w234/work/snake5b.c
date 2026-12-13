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
static int inB[NV];
static int buf[2*NV];
static int head, plen;
static int bpath[NV], blen=0;
static int bseg[NV], nbseg;
static int gpath[NV], glen, gbest[NV], gbestlen, besttotal;
static long budget;
static unsigned long long rngs=88172645463325252ULL;
static inline unsigned long long rnd(){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return rngs;}
static inline int rndi(int n){ return (int)(rnd()%(unsigned long long)n);}
static inline int vid(int x,int y,int z){ return (x*NY+y)*NZ+z; }
#define P(i) buf[head+(i)]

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
static inline void addback(int v){ buf[head+plen++]=v; inpath[v]=1; for(int k=0;k<6;k++) cnt[adj[v][k]]++; }
static inline void rmback(void){ int v=buf[head+ --plen]; inpath[v]=0; for(int k=0;k<6;k++) cnt[adj[v][k]]--; }

static inline int adjacent(int a,int b){ for(int k=0;k<6;k++) if(adj[a][k]==b) return 1; return 0; }

/* candidate validity for growing from current end */
static inline int validcand(int w){
  if(inpath[w]||inB[w]||cnt[w]!=1) return 0;
  for(int k=0;k<6;k++){ int u=adj[w][k]; if(inB[u] && u!=bseg[0]) return 0; }
  return 1;
}
static inline int lookahead(int w){
  inpath[w]=1; for(int k=0;k<6;k++) cnt[adj[w][k]]++;
  int n=0;
  for(int k=0;k<6;k++){ int u=adj[w][k]; if(validcand(u)) n++; }
  inpath[w]=0; for(int k=0;k<6;k++) cnt[adj[w][k]]--;
  return n;
}

void writebest(void){
  FILE*f=fopen("best.txt","w");
  for(int i=0;i<blen;i++){
    int v=bpath[i]; int z=v%NZ; int y=(v/NZ)%NY; int x=v/(NZ*NY);
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
}

void dfs(void){
  if(budget<=0) return;
  if(plen+budget<=besttotal-nbseg) { budget=0; return; }
  budget--;
  if(nbseg==0 && plen>besttotal){ besttotal=plen; gbestlen=glen; memcpy(gbest,gpath,sizeof(int)*glen); }
  int e=buf[head+plen-1];
  if(nbseg>0 && cnt[bseg[0]]==1 && adjacent(e,bseg[0])){
    /* close */
    int tot=plen+nbseg;
    if(tot>besttotal){ besttotal=tot; gbestlen=glen; memcpy(gbest,gpath,sizeof(int)*glen); }
    return; /* cannot grow further from this end */
  }
  int ca[6]; int na=0;
  for(int k=0;k<6;k++){ int w=adj[e][k]; if(validcand(w)) ca[na++]=w; }
  if(na==0) return;
  int key[6], idx[6];
  for(int i=0;i<na;i++){ key[i]=lookahead(ca[i])*64 + rndi(64); idx[i]=i; }
  for(int i=1;i<na;i++){ int kk=key[i],vv=ca[i],j=i-1; while(j>=0&&key[j]>kk){key[j+1]=key[j];ca[j+1]=ca[j];j--;} key[j+1]=kk;ca[j+1]=vv; }
  for(int i=0;i<na;i++){
    if(budget<=0) return;
    int w=ca[i];
    addback(w); gpath[glen++]=w;
    dfs();
    glen--; rmback();
  }
}

int main(int argc,char**argv){
  double tmax = argc>1?atof(argv[1]):10.0;
  long B = argc>2?atol(argv[2]):30000;
  int maxhole = argc>3?atoi(argv[3]):60;
  rngs ^= (unsigned long long)time(NULL)*2654435761ULL ^ ((unsigned long long)getpid()<<17);
  build();
  clock_t t0=clock();
  head=HALF; plen=0; memset(cnt,0,sizeof cnt); memset(inpath,0,sizeof inpath); memset(inB,0,sizeof inB);
  if(argc>4){
    FILE*f=fopen(argv[4],"r"); int x,y,z;
    while(fscanf(f,"%d %d %d",&x,&y,&z)==3){ bpath[blen++]=vid(x,y,z); }
    fclose(f); writebest();
  } else {
  addback(rndi(NV)); nbseg=0; besttotal=0; glen=0;
  budget=200000; dfs();
  blen=1+gbestlen; bpath[0]=buf[head]; memcpy(bpath+1,gbest,sizeof(int)*gbestlen);
  writebest();
  }
  long iters=0; int fails=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < tmax){
    iters++;
    if(fails>500){
      /* restart from random */
      head=HALF; plen=0; memset(cnt,0,sizeof cnt); memset(inpath,0,sizeof inpath); memset(inB,0,sizeof inB);
      int st=rndi(NV); addback(st); nbseg=0; besttotal=0; glen=0; budget=200000; dfs();
      if(1+gbestlen>blen){ blen=1+gbestlen; bpath[0]=st; memcpy(bpath+1,gbest,sizeof(int)*gbestlen); writebest(); }
      fails=0; continue;
    }
    /* choose hole: [i, j) of current best */
    int L = 1+rndi(maxhole);
    int i,j;
    if(rndi(3)==0){ j=blen; i=blen-L; if(i<1) i=1; }
    else { i = rndi(blen+1); j = i+L; if(j>blen) j=blen; }
    if(j<=i){ i=blen-1; j=blen; }
    /* copy B segment */
    nbseg = blen-j;
    for(int k=0;k<nbseg;k++) bseg[k]=bpath[j+k];
    if(rndi(2) && nbseg>1){ for(int a=0,b=nbseg-1;a<b;a++,b--){int t=bseg[a];bseg[a]=bseg[b];bseg[b]=t;} }
    /* set up A */
    head=HALF; plen=0; memset(cnt,0,sizeof cnt); memset(inpath,0,sizeof inpath); memset(inB,0,sizeof inB);
    for(int k=0;k<nbseg;k++) inB[bseg[k]]=1;
    for(int k=0;k<i;k++) addback(bpath[k]);
    glen=0; besttotal = (nbseg==0? i : 0);
    if(nbseg==0){ gbestlen=0; }
    budget=B;
    int before=blen;
    dfs();
    if(besttotal>blen){
      /* build new full path */
      int n=0;
      for(int k=0;k<i;k++) bpath[n++]=buf[head+k];
      for(int k=0;k<gbestlen;k++) bpath[n++]=gbest[k];
      for(int k=0;k<nbseg;k++) bpath[n++]=bseg[k];
      blen=n; writebest();
    }
    if(blen==before) fails++; else fails=0;
  }
  printf("blen=%d iters=%ld\n",blen,iters);
  return 0;
}
