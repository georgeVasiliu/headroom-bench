#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAXN 512
static int A,B,C,N;
static int nbr[MAXN][6];
static int cnt[MAXN];
static int inpath[MAXN];
static int path[MAXN], pathlen;
static int bestpath[MAXN], bestlen;
static int Bbuf[MAXN], Blen;
static int bestA[MAXN], bestAlen;
static int besttotal, bestclose;
static int dfscount, dfsbudget;
static int orig[MAXN]; static int origlen;

static unsigned long long rs;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int n){ return (int)(xr()%(unsigned)n); }
static int idx(int x,int y,int z){ return (x*B+y)*C+z; }

static void build(void){
  N=A*B*C;
  for(int x=0;x<A;x++)for(int y=0;y<B;y++)for(int z=0;z<C;z++){
    int v=idx(x,y,z),d=0;
    if(A>1){ nbr[v][d++]=idx((x+1)%A,y,z); nbr[v][d++]=idx((x+A-1)%A,y,z); }
    if(B>1){ nbr[v][d++]=idx(x,(y+1)%B,z); nbr[v][d++]=idx(x,(y+B-1)%B,z); }
    if(C>1){ nbr[v][d++]=idx(x,y,(z+1)%C); nbr[v][d++]=idx(x,y,(z+C-1)%C); }
    for(;d<6;d++) nbr[v][d]=-1;
  }
}
static inline void addv(int v){ inpath[v]=1; path[pathlen++]=v; for(int i=0;i<6;i++){int u=nbr[v][i]; if(u>=0) cnt[u]++;} }
static inline void remv(void){ int v=path[--pathlen]; inpath[v]=0; for(int i=0;i<6;i++){int u=nbr[v][i]; if(u>=0) cnt[u]--;} }
static void reset(void){ pathlen=0; memset(inpath,0,sizeof inpath); memset(cnt,0,sizeof cnt); }
static inline int adjacent(int a,int b){ for(int i=0;i<6;i++) if(nbr[a][i]==b) return 1; return 0; }

static inline int cands(int e,int *c){
  int nc=0;
  for(int i=0;i<6;i++){ int u=nbr[e][i]; if(u>=0 && !inpath[u] && cnt[u]==1) c[nc++]=u; }
  return nc;
}
static void grow(void){
  int c[6];
  for(;;){
    int nc=cands(path[pathlen-1],c);
    if(!nc) return;
    addv(c[nc==1?0:rnd(nc)]);
  }
}

/* validate current path: each vertex's in-S neighbours must be exactly its path neighbours */
static int validate(void){
  for(int i=0;i<pathlen;i++){
    int v=path[i], d=0;
    for(int k=0;k<6;k++){ int u=nbr[v][k]; if(u>=0 && inpath[u]) d++; }
    int exp = (i==0||i==pathlen-1) ? 1 : 2;
    if(pathlen==1) exp=0;
    if(d!=exp) return 0;
  }
  return 1;
}

static void dfs_rec(void){
  int tot=pathlen;
  if(Blen>0){
    int e=path[pathlen-1], b=Bbuf[0];
    if(cnt[b]==1 && adjacent(e,b)){
      int t2=tot+Blen;
      if(t2>besttotal){ besttotal=t2; bestAlen=pathlen; memcpy(bestA,path,sizeof(int)*pathlen); bestclose=1; }
    }
  }
  if(tot>besttotal){ besttotal=tot; bestAlen=pathlen; memcpy(bestA,path,sizeof(int)*pathlen); bestclose=0; }
  if(++dfscount>=dfsbudget) return;
  int c[6];
  int nc=cands(path[pathlen-1],c);
  for(int i=nc-1;i>0;i--){ int j=rnd(i+1); int t=c[i];c[i]=c[j];c[j]=t; }
  for(int i=0;i<nc;i++){
    addv(c[i]); dfs_rec(); remv();
    if(dfscount>=dfsbudget) return;
  }
}

static double tlimit;
static inline double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

int main(int argc,char**argv){
  A=atoi(argv[1]); B=atoi(argv[2]); C=atoi(argv[3]);
  rs = argc>4? strtoull(argv[4],0,10)*2654435761ULL+12345 : 88172645463325252ULL;
  if(!rs) rs=12345;
  tlimit = argc>5? atof(argv[5]) : 10.0;
  int Lmax = argc>6? atoi(argv[6]) : 40;
  dfsbudget = argc>7? atoi(argv[7]) : 30000;
  build();
  double t0=now();
  bestlen=0;
  long long iters=0, acc=0;

  reset();
  {FILE*g=fopen("/work/start.txt","r"); int x,y,z,got=0;
   if(g){ while(fscanf(g,"%d %d %d",&x,&y,&z)==3){ if(pathlen<N) addv((x*B+y)*C+z); got++; } fclose(g);}
   if(!got){ addv(rnd(N)); grow(); } }
  memcpy(bestpath,path,sizeof(int)*pathlen); bestlen=pathlen;

  while(now()-t0 < tlimit){
    iters++;
    int m=pathlen;
    if(m<3){ reset(); addv(rnd(N)); grow(); continue; }
    /* choose segment [i,j) to remove */
    int s = 1+rnd(Lmax);
    if(s>m-1) s=m-1;
    int i,j;
    int r=rnd(10);
    if(r<6){ i=m-s; j=m; }                    /* tail */
    else if(r<8){ i=rnd(m-s+1); j=i+s; }       /* anywhere */
    else { j=s; i=0; }                         /* head */
    if(j>m) j=m;
    if(i>=j) continue;
    /* save tail */
    origlen=m; memcpy(orig,path,sizeof(int)*m);
    Blen=m-j;
    memcpy(Bbuf,path+j,sizeof(int)*Blen);
    while(pathlen>i) remv();
    besttotal=-1; bestAlen=0; bestclose=0;
    dfscount=0;
    /* record current state first */
    besttotal=pathlen; bestAlen=pathlen; memcpy(bestA,path,sizeof(int)*pathlen); bestclose=0;
    dfs_rec();
    if(besttotal>m){
      reset();
      for(int k=0;k<bestAlen;k++) addv(bestA[k]);
      if(bestclose){
        for(int k=0;k<Blen;k++) addv(Bbuf[k]);
        if(!validate()){
          reset(); for(int k=0;k<bestAlen;k++) addv(bestA[k]);
        }
      }
      if(pathlen>bestlen){ bestlen=pathlen; memcpy(bestpath,path,sizeof(int)*pathlen); }
      acc++;
    } else {
      reset();
      for(int k=0;k<origlen;k++) addv(orig[k]);
    }
  }
  {FILE*g=fopen("/work/ils.txt","w");
  for(int i=0;i<bestlen;i++){int v=bestpath[i];int z=v%C;int y=(v/C)%B;int x=v/(B*C);fprintf(g,"%d %d %d\n",x,y,z);} fclose(g);}
  printf("%dx%dx%d best %d iters %lld acc %lld\n",A,B,C,bestlen,iters,acc);
  return 0;
}
