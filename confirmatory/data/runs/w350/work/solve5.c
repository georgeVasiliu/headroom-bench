#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 504
#define MAXC 64
#define MAXL 520

static int nbr[N][6];
static int inS[N], deg[N];
typedef struct { int n; int v[MAXL]; } Path;
static Path comp[MAXC];
static int ncomp, total;
static int compIdx[N];
static int bestLen=0, bestArr[MAXL];
static unsigned long long rs=0x9E3779B97F4A7C15ULL;
static inline unsigned rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>11); }
static inline double rnd01(void){ return (rnd()&0xFFFFFF)/16777216.0; }
static double nowt(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }
static inline int vid(int x,int y,int z){ return (x*8+y)*9+z; }
static double LAM=2.0;

static void build(void){
  int dx[6]={1,-1,0,0,0,0}, dy[6]={0,0,1,-1,0,0}, dz[6]={0,0,0,0,1,-1};
  for(int x=0;x<7;x++)for(int y=0;y<8;y++)for(int z=0;z<9;z++){
    int v=vid(x,y,z);
    for(int i=0;i<6;i++){
      int a=(x+dx[i]+7)%7,b=(y+dy[i]+8)%8,c=(z+dz[i]+9)%9;
      nbr[v][i]=vid(a,b,c);
    }
  }
}
static inline void addv(int u){ inS[u]=1; for(int k=0;k<6;k++) deg[nbr[u][k]]++; }
static inline void remv(int u){ inS[u]=0; for(int k=0;k<6;k++) deg[nbr[u][k]]--; }
static void clear_all(void){ memset(inS,0,sizeof inS); memset(deg,0,sizeof deg); ncomp=0; total=0; }

static void deleteComp(int ci){
  if(ci!=ncomp-1){
    comp[ci]=comp[ncomp-1];
    for(int i=0;i<comp[ci].n;i++) compIdx[comp[ci].v[i]]=ci;
  }
  ncomp--;
}

/* returns change in cost */
static double doRemove(int v){
  int ci=compIdx[v]; Path*q=&comp[ci];
  int p=-1; for(int j=0;j<q->n;j++) if(q->v[j]==v){p=j;break;}
  double d=1.0;
  if(p==0){
    memmove(&q->v[0],&q->v[1],(q->n-1)*sizeof(int)); q->n--;
    if(q->n==0){ deleteComp(ci); d+=LAM; }
  } else if(p==q->n-1){
    q->n--;
  } else {
    int rest=q->n-p-1;
    if(ncomp>=MAXC) return 1e9;
    int ni=ncomp++;
    comp[ni].n=rest; memcpy(comp[ni].v,&q->v[p+1],rest*sizeof(int));
    for(int i=0;i<rest;i++) compIdx[comp[ni].v[i]]=ni;
    q->n=p;
    d-=LAM;
  }
  remv(v); total--;
  return d;
}

/* returns change in cost, or 1e9 if illegal */
static double doAdd(int v){
  int k=deg[v];
  double d=-1.0;
  if(k==0){
    if(ncomp>=MAXC) return 1e9;
    int ni=ncomp++;
    comp[ni].n=1; comp[ni].v[0]=v; compIdx[v]=ni;
    d+=LAM;
  } else if(k==1){
    int w=-1; for(int j=0;j<6;j++) if(inS[nbr[v][j]]){ w=nbr[v][j]; break; }
    int ci=compIdx[w]; Path*q=&comp[ci];
    if(q->n==1 || q->v[0]==w){
      memmove(&q->v[1],&q->v[0],q->n*sizeof(int)); q->v[0]=v; q->n++;
    } else if(q->v[q->n-1]==w){
      q->v[q->n++]=v;
    } else return 1e9;
    compIdx[v]=ci;
  } else if(k==2){
    int a=-1,b=-1;
    for(int j=0;j<6;j++){ int w=nbr[v][j]; if(inS[w]){ if(a<0) a=w; else b=w; } }
    int ca=compIdx[a], cb=compIdx[b];
    if(ca==cb) return 1e9;
    Path*A=&comp[ca],*B=&comp[cb];
    int ea = (A->n==1)||(A->v[0]==a)||(A->v[A->n-1]==a);
    int eb = (B->n==1)||(B->v[0]==b)||(B->v[B->n-1]==b);
    if(!ea||!eb) return 1e9;
    int tmp[MAXL]; int t=0;
    if(A->v[A->n-1]==a){ for(int i=0;i<A->n;i++) tmp[t++]=A->v[i]; }
    else { for(int i=A->n-1;i>=0;i--) tmp[t++]=A->v[i]; }
    tmp[t++]=v;
    if(B->v[0]==b){ for(int i=0;i<B->n;i++) tmp[t++]=B->v[i]; }
    else { for(int i=B->n-1;i>=0;i--) tmp[t++]=B->v[i]; }
    int keep = ca<cb?ca:cb, drop = ca<cb?cb:ca;
    comp[keep].n=t; memcpy(comp[keep].v,tmp,t*sizeof(int));
    for(int i=0;i<t;i++) compIdx[comp[keep].v[i]]=keep;
    if(drop!=ncomp-1){ comp[drop]=comp[ncomp-1]; for(int i=0;i<comp[drop].n;i++) compIdx[comp[drop].v[i]]=drop; }
    ncomp--;
    d-=LAM;
  } else return 1e9;
  addv(v); total++;
  return d;
}

static int growstep(int bias){
  int bsc=1<<30,bt=-1,bi=-1,bs=0,bu=-1;
  for(int i=0;i<ncomp;i++){
    Path*p=&comp[i]; int ne=p->n==1?1:2;
    for(int s=0;s<ne;s++){
      int e = s==0? p->v[0] : p->v[p->n-1];
      for(int k=0;k<6;k++){
        int u=nbr[e][k];
        if(inS[u]) continue;
        int du=deg[u];
        if(du==1){
          int sc=0; for(int j=0;j<6;j++){ int w=nbr[u][j]; if(!inS[w]&&deg[w]==0) sc++; }
          sc=sc*16+(int)(rnd()%16)+bias;
          if(sc<bsc){bsc=sc;bt=0;bi=i;bs=s;bu=u;}
        } else if(du==2){
          int a=-1,b=-1;
          for(int j=0;j<6;j++){ int w=nbr[u][j]; if(inS[w]){ if(a<0)a=w; else b=w; } }
          if(a<0||b<0) continue;
          if(compIdx[a]==compIdx[b]) continue;
          int ca=compIdx[a],cb=compIdx[b];
          if(!((comp[ca].n==1)||comp[ca].v[0]==a||comp[ca].v[comp[ca].n-1]==a)) continue;
          if(!((comp[cb].n==1)||comp[cb].v[0]==b||comp[cb].v[comp[cb].n-1]==b)) continue;
          int sc=(int)(rnd()%16);
          if(sc<bsc){bsc=sc;bt=1;bi=i;bs=s;bu=u;}
        }
      }
    }
  }
  if(bt<0) return 0;
  doAdd(bu);
  return 1;
}

static void write_sol(const char*fn,const int*p,int len){
  FILE*f=fopen(fn,"w"); if(!f) return;
  for(int i=0;i<len;i++){ int v=p[i]; fprintf(f,"%d %d %d\n",v/72,(v%72)/9,v%9); }
  fclose(f);
}

int main(int argc,char**argv){
  unsigned seed = argc>1?(unsigned)strtoul(argv[1],0,10):1;
  double TL = argc>2?atof(argv[2]):10.0;
  const char*outf = argc>3?argv[3]:"best.txt";
  if(argc>4) LAM=atof(argv[4]);
  double Thi = argc>5?atof(argv[5]):1.2;
  rs = seed*0x9E3779B97F4A7C15ULL + 777;
  for(int i=0;i<50;i++) rnd();
  build();
  clear_all();
  double t0=nowt();
  double cost=0;
  long iters=0;
  double cycleLen=2.0;
  while(nowt()-t0<TL){
    double frac=fmod((nowt()-t0)/cycleLen,1.0);
    double T=Thi*exp(log(0.04/Thi)*frac);
    for(int inner=0;inner<20000;inner++){
      int v=(int)(rnd()%N);
      double d;
      if(inS[v]) d=doRemove(v); else d=doAdd(v);
      if(d<1e8){
        if(d<=0||rnd01()<exp(-d/T)){ cost+=d; }
        else { if(inS[v]) doAdd(v); else doRemove(v); }
      }
      iters++;
      if(ncomp==1&&total>bestLen){ bestLen=total; memcpy(bestArr,comp[0].v,total*sizeof(int)); write_sol(outf,bestArr,bestLen);
        if(getenv("V")) fprintf(stderr,"t=%.1f len=%d it=%ld\n",nowt()-t0,bestLen,iters); }
    }
  }
  fprintf(stderr,"seed=%u best=%d iters=%ld ncomp=%d total=%d\n",seed,bestLen,iters,ncomp,total);
  write_sol(outf,bestArr,bestLen);
  return 0;
}
