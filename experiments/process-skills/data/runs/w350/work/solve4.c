#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 504
#define MAXC 20
#define MAXL 520

static int nbr[N][6];
static int inS[N], deg[N];
typedef struct { int n; int v[MAXL]; } Path;
static Path comp[MAXC];
static int ncomp, total;
static int compIdx[N];
static int bestLen=0, bestArr[MAXL];
static Path sv[MAXC]; static int svn;
static unsigned long long rs=0x9E3779B97F4A7C15ULL;
static inline unsigned rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>11); }
static inline double rnd01(void){ return (rnd()&0xFFFFFF)/16777216.0; }
static double nowt(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }
static inline int vid(int x,int y,int z){ return (x*8+y)*9+z; }
static double NOISE=0.15;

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

static void load_path(const int*p,int len){
  clear_all();
  comp[0].n=len; memcpy(comp[0].v,p,len*sizeof(int)); ncomp=1; total=len;
  for(int i=0;i<len;i++){ compIdx[p[i]]=0; addv(p[i]); }
}
static void save_cur(void){ svn=ncomp; for(int i=0;i<ncomp;i++){ sv[i].n=comp[i].n; memcpy(sv[i].v,comp[i].v,comp[i].n*sizeof(int)); } }
static void load_cur(void){
  clear_all(); ncomp=svn;
  for(int i=0;i<ncomp;i++){ comp[i].n=sv[i].n; memcpy(comp[i].v,sv[i].v,sv[i].n*sizeof(int));
    for(int j=0;j<comp[i].n;j++){ compIdx[comp[i].v[j]]=i; addv(comp[i].v[j]); }
    total+=comp[i].n; }
}
static void save_best(void){ bestLen=total; memcpy(bestArr,comp[0].v,total*sizeof(int)); }
static inline int endKind(int v){
  int c=compIdx[v]; Path*p=&comp[c];
  if(p->n==1) return 0;
  if(p->v[0]==v) return 0;
  if(p->v[p->n-1]==v) return 1;
  return -1;
}

#define MAXCAN 300
static int cu[MAXCAN], csc[MAXCAN], cty[MAXCAN], cci[MAXCAN], csd[MAXCAN];

static int growstep(int bias){
  int nc=0;
  for(int i=0;i<ncomp;i++){
    Path*p=&comp[i];
    int ne = p->n==1?1:2;
    for(int s=0;s<ne;s++){
      int e = s==0? p->v[0] : p->v[p->n-1];
      for(int k=0;k<6;k++){
        int u=nbr[e][k];
        if(inS[u]) continue;
        int du=deg[u];
        if(du==1){
          if(nc>=MAXCAN) continue;
          int sc=0;
          for(int j=0;j<6;j++){ int w=nbr[u][j]; if(!inS[w]&&deg[w]==0) sc++; }
          cu[nc]=u; csc[nc]=sc*16+(int)(rnd()%16)+bias; cty[nc]=0; cci[nc]=i; csd[nc]=s; nc++;
        } else if(du==2){
          int a=-1,b=-1;
          for(int j=0;j<6;j++){ int w=nbr[u][j]; if(inS[w]){ if(a<0) a=w; else b=w; } }
          if(a<0||b<0) continue;
          if(compIdx[a]==compIdx[b]) continue;
          if(endKind(a)<0||endKind(b)<0) continue;
          if(nc>=MAXCAN) continue;
          cu[nc]=u; csc[nc]=(int)(rnd()%16); cty[nc]=1; cci[nc]=i; csd[nc]=s; nc++;
        }
      }
    }
  }
  if(nc==0) return 0;
  int pick=-1;
  if(rnd01()<NOISE){ pick=(int)(rnd()%nc); }
  else { int bs=1<<30; for(int i=0;i<nc;i++) if(csc[i]<bs){bs=csc[i];pick=i;} }
  int bt=cty[pick], bi=cci[pick], bside=csd[pick], bu=cu[pick];
  if(bt==0){
    Path*p=&comp[bi];
    if(bside==0){ memmove(&p->v[1],&p->v[0],p->n*sizeof(int)); p->v[0]=bu; p->n++; }
    else { p->v[p->n++]=bu; }
    compIdx[bu]=bi; addv(bu); total++;
  } else {
    int a=-1,b=-1;
    for(int j=0;j<6;j++){ int w=nbr[bu][j]; if(inS[w]){ if(a<0) a=w; else b=w; } }
    int ca=compIdx[a], cb=compIdx[b];
    Path*A=&comp[ca], *B=&comp[cb];
    int tmp[MAXL]; int t=0;
    if(A->v[A->n-1]==a){ for(int i=0;i<A->n;i++) tmp[t++]=A->v[i]; }
    else { for(int i=A->n-1;i>=0;i--) tmp[t++]=A->v[i]; }
    tmp[t++]=bu;
    if(B->v[0]==b){ for(int i=0;i<B->n;i++) tmp[t++]=B->v[i]; }
    else { for(int i=B->n-1;i>=0;i--) tmp[t++]=B->v[i]; }
    int keep = ca<cb?ca:cb, drop = ca<cb?cb:ca;
    comp[keep].n=t; memcpy(comp[keep].v,tmp,t*sizeof(int));
    for(int i=0;i<t;i++) compIdx[comp[keep].v[i]]=keep;
    if(drop!=ncomp-1){
      comp[drop]=comp[ncomp-1];
      for(int i=0;i<comp[drop].n;i++) compIdx[comp[drop].v[i]]=drop;
    }
    ncomp--;
    addv(bu); total++;
  }
  return 1;
}

static void remove_block(int ci,int p,int L){
  Path*q=&comp[ci];
  int n=q->n;
  for(int i=p;i<p+L;i++) remv(q->v[i]);
  total-=L;
  int rest=n-p-L;
  if(p==0){
    memmove(&q->v[0],&q->v[L],rest*sizeof(int)); q->n=rest;
    if(q->n==0){
      if(ci!=ncomp-1){
        comp[ci]=comp[ncomp-1];
        for(int i=0;i<comp[ci].n;i++) compIdx[comp[ci].v[i]]=ci;
      }
      ncomp--;
    }
  } else if(rest==0){ q->n=p; }
  else {
    int ni=ncomp++;
    comp[ni].n=rest;
    memcpy(comp[ni].v,&q->v[p+L],rest*sizeof(int));
    for(int i=0;i<rest;i++) compIdx[comp[ni].v[i]]=ni;
    q->n=p;
  }
}

static void write_sol(const char*fn,const int*p,int len){
  FILE*f=fopen(fn,"w"); if(!f) return;
  for(int i=0;i<len;i++){
    int v=p[i]; int x=v/72, r=v%72, y=r/9, z=r%9;
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
}

static int randstart(void){
  clear_all();
  int s=(int)(rnd()%N);
  comp[0].n=1; comp[0].v[0]=s; ncomp=1; total=1; compIdx[s]=0; addv(s);
  while(growstep(256));
  int bi=0; for(int i=1;i<ncomp;i++) if(comp[i].n>comp[bi].n) bi=i;
  return comp[bi].n;
}

int main(int argc,char**argv){
  unsigned seed = argc>1?(unsigned)strtoul(argv[1],0,10):1;
  double TL = argc>2?atof(argv[2]):10.0;
  const char*outf = argc>3?argv[3]:"best.txt";
  int LMAX = argc>4?atoi(argv[4]):40;
  if(argc>5) NOISE=atof(argv[5]);
  rs = seed*0x9E3779B97F4A7C15ULL + 777;
  for(int i=0;i<50;i++) rnd();
  build();
  double t0=nowt();
  bestLen=0;
  for(int t=0;t<8;t++){
    int l=randstart();
    if(l>bestLen){ int bi=0; for(int i=1;i<ncomp;i++) if(comp[i].n>comp[bi].n) bi=i;
      memcpy(bestArr,comp[bi].v,comp[bi].n*sizeof(int)); bestLen=l; }
  }
  load_path(bestArr,bestLen);
  write_sol(outf,bestArr,bestLen);
  long iters=0; int badCount=0;
  double T=1.2;
  int curlen=bestLen;
  while(nowt()-t0<TL){
    save_cur();
    int bi=0; for(int i=1;i<ncomp;i++) if(comp[i].n>comp[bi].n) bi=i;
    int n=comp[bi].n;
    if(n<2){ load_path(bestArr,bestLen); continue; }
    if(rnd01()<0.75){
      int L = 1 + (int)(rnd()%(unsigned)LMAX);
      if(L>=n) L=n-1;
      int p = (int)(rnd()%(unsigned)(n-L+1));
      remove_block(bi,p,L);
    } else {
      int c=(int)(rnd()%N);
      int r=1+(int)(rnd()%2);
      /* remove all S vertices within distance r of c */
      static int q[600],seen[N],d0[N]; int qh=0,qt=0; memset(seen,0,sizeof seen);
      q[qt++]=c; seen[c]=1; d0[c]=0;
      while(qh<qt){ int v=q[qh++]; if(d0[v]>=r) continue;
        for(int k=0;k<6;k++){ int w=nbr[v][k]; if(!seen[w]){ seen[w]=1; d0[w]=d0[v]+1; q[qt++]=w; } } }
      for(int i=0;i<qt;i++){ int v=q[i]; if(inS[v]){ int ci=compIdx[v]; Path*p=&comp[ci];
          int pos=-1; for(int j=0;j<p->n;j++) if(p->v[j]==v){pos=j;break;}
          if(pos>=0) remove_block(ci,pos,1); } }
    }
    while(growstep(256));
    iters++;
    if(ncomp==1){
      if(total>bestLen){ save_best(); write_sol(outf,bestArr,bestLen); badCount=0;
        if(getenv("V")) fprintf(stderr,"t=%.1f len=%d it=%ld\n",nowt()-t0,bestLen,iters); }
      else if(total<curlen){
        double d=total-curlen;
        if(rnd01()<exp(d/T)){ curlen=total; } else { load_cur(); }
      } else curlen=total;
    } else {
      badCount++;
      if(badCount>300){ load_path(bestArr,bestLen); curlen=bestLen; badCount=0; }
    }
    if(ncomp>8){ load_path(bestArr,bestLen); }
  }
  fprintf(stderr,"seed=%u best=%d iters=%ld\n",seed,bestLen,iters);
  write_sol(outf,bestArr,bestLen);
  return 0;
}
