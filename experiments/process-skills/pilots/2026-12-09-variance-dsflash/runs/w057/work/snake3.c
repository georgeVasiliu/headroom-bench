#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static int NX, NY, NZ, NV;
static int *nbr;      /* NV x 6 */
static int *path, *pos, *cnt, *best, *save, *dfsbest;
static int m, bestm, savem, dfsbestm;
static long nodes, budget;

static unsigned long long rngstate = 88172645463325252ULL;
static inline unsigned long long xrand(void){ rngstate ^= rngstate<<13; rngstate ^= rngstate>>7; rngstate ^= rngstate<<17; return rngstate; }
static inline int rnd(int n){ return (int)(xrand() % (unsigned)n); }
static inline double rndd(void){ return (double)(xrand()>>11) * (1.0/9007199254740992.0); }

static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }
static double t0, tlim;

static inline int nbrv(int v,int k){ return nbr[v*6+k]; }

static void init_graph(void){
  int x,y,z;
  nbr = malloc(sizeof(int)*NV*6);
  for(z=0;z<NZ;z++)for(y=0;y<NY;y++)for(x=0;x<NX;x++){
    int v = x + NX*(y + NY*z);
    int *p = nbr + 6*v;
    p[0] = ((x+1)%NX) + NX*(y + NY*z);
    p[1] = ((x+NX-1)%NX) + NX*(y + NY*z);
    p[2] = x + NX*(((y+1)%NY) + NY*z);
    p[3] = x + NX*(((y+NY-1)%NY) + NY*z);
    p[4] = x + NX*(y + NY*((z+1)%NZ));
    p[5] = x + NX*(y + NY*((z+NZ-1)%NZ));
  }
}
static inline void addv(int v){ path[m]=v; pos[v]=m; m++; int k; for(k=0;k<6;k++) cnt[nbr[6*v+k]]++; }
static inline void popv(void){ int v=path[--m]; pos[v]=-1; int k; for(k=0;k<6;k++) cnt[nbr[6*v+k]]--; }
static void reverse_path(void){ int i; for(i=0;i<m/2;i++){int t=path[i];path[i]=path[m-1-i];path[m-1-i]=t;} for(i=0;i<m;i++) pos[path[i]]=i; }
static void clear_state(void){ memset(pos,-1,sizeof(int)*NV); memset(cnt,0,sizeof(int)*NV); m=0; }

static int cand[6];
static int dfs_collect(void){
  int e=path[m-1], nc=0, k;
  for(k=0;k<6;k++){ int u=nbr[6*e+k]; if(pos[u]<0 && cnt[u]==1) cand[nc++]=u; }
  return nc;
}
static int score_of(int u){ int s=0,k; for(k=0;k<6;k++){ int w=nbr[6*u+k]; if(pos[w]<0 && cnt[w]==0) s++; } return s; }

/* DFS regrow with node budget; finds longest extension of current path */
static void dfs_regrow(void){
  int nc, k;
  if(m>dfsbestm){ dfsbestm=m; memcpy(dfsbest,path,sizeof(int)*m); }
  if(++nodes>budget) return;
  if(now()-t0>tlim) return;
  nc = dfs_collect();
  if(nc==0) return;
  /* score candidates */
  int sc[6], idx[6];
  for(k=0;k<nc;k++){ sc[k]=score_of(cand[k]); idx[k]=k; }
  /* randomized: with prob p sort descending by score, else shuffle */
  if(rndd()<0.6){
    int i,j;
    for(i=0;i<nc;i++)for(j=i+1;j<nc;j++) if(sc[idx[j]]>sc[idx[i]]){int t=idx[i];idx[i]=idx[j];idx[j]=t;}
  } else {
    int i; for(i=nc-1;i>0;i--){int j=rnd(i+1);int t=idx[i];idx[i]=idx[j];idx[j]=t;}
  }
  for(k=0;k<nc;k++){
    int u=cand[idx[k]];
    addv(u);
    dfs_regrow();
    popv();
    if(nodes>budget || now()-t0>tlim) return;
  }
}

static void greedy_regrow(double bias){
  for(;;){
    int nc=dfs_collect();
    if(nc==0) break;
    int pick;
    if(nc==1) pick=cand[0];
    else if(rndd()<bias){ int k,bi=0,bs=-1; for(k=0;k<nc;k++){int s=score_of(cand[k]); if(s>bs){bs=s;bi=k;}} pick=cand[bi]; }
    else pick=cand[rnd(nc)];
    addv(pick);
  }
}


static void validate(const char*where){
  int i,k; int seen[NV];
  memset(seen,0,sizeof(int)*NV);
  for(i=0;i<m;i++){ if(seen[path[i]]){fprintf(stderr,"DUP %d %s\n",i,where);exit(1);} seen[path[i]]=1; }
  for(i=0;i+1<m;i++){ int ok=0; for(k=0;k<6;k++) if(nbr[6*path[i]+k]==path[i+1]) ok=1;
    if(!ok){fprintf(stderr,"NOTADJ %d %s (v=%d,%d)\n",i,where,path[i],path[i+1]);exit(1);} }
  int c2[NV]; memset(c2,0,sizeof(int)*NV);
  for(i=0;i<m;i++) for(k=0;k<6;k++) c2[nbr[6*path[i]+k]]++;
  for(i=0;i<NV;i++) if(c2[i]!=cnt[i]){fprintf(stderr,"CNT %s\n",where);exit(1);}
  for(i=0;i<m;i++) if(pos[path[i]]!=i){fprintf(stderr,"POS %s\n",where);exit(1);}
}

static void save_best(const char*fn){
  FILE*f=fopen(fn,"w"); int i;
  for(i=0;i<bestm;i++){ int v=best[i]; int z=v/(NX*NY), r=v%(NX*NY), y=r/NX, x=r%NX; fprintf(f,"%d %d %d\n",x,y,z); }
  fclose(f);
}

int main(int argc,char**argv){
  NX = (argc>1)?atoi(argv[1]):7;
  NY = (argc>2)?atoi(argv[2]):8;
  NZ = (argc>3)?atoi(argv[3]):9;
  tlim = (argc>4)?atof(argv[4]):10.0;
  if(argc>5) rngstate ^= (unsigned long long)atoi(argv[5])*0x9E3779B97F4A7C15ULL;
  budget = (argc>6)?atol(argv[6]):2000;
  const char*outfn=(argc>7)?argv[7]:"best.txt";
  double bias=(argc>8)?atof(argv[8]):0.6;
  NV=NX*NY*NZ;
  path=malloc(sizeof(int)*NV); pos=malloc(sizeof(int)*NV); cnt=malloc(sizeof(int)*NV);
  best=malloc(sizeof(int)*NV); save=malloc(sizeof(int)*NV); dfsbest=malloc(sizeof(int)*NV);
  init_graph();
  t0=now(); bestm=0; long iters=0;
  /* initial: random start + greedy */
  clear_state(); addv(rnd(NV)); greedy_regrow(bias);
  bestm=m; memcpy(best,path,sizeof(int)*m);
  fprintf(stderr,"init %d\n",bestm);
  while(now()-t0<tlim){
    iters++;
    memcpy(save,path,sizeof(int)*m); savem=m;
    if(savem<2) { clear_state(); addv(rnd(NV)); greedy_regrow(bias); continue; }
    int k;
    double r=rndd();
    if(r<0.55) k=1+rnd(5);
    else if(r<0.85) k=5+rnd(15);
    else if(r<0.97) k=15+rnd(40);
    else k=40+rnd(100);
    if(k>=savem) k=savem-1;
    { int i; for(i=0;i<k;i++) popv(); }
    if(rnd(2)) reverse_path();
    nodes=0; dfsbestm=0;
    dfs_regrow();
    validate("afterdfs");
    /* take dfs best */
    if(dfsbestm>m){ int i; for(i=m;i<dfsbestm;i++) addv(dfsbest[i]); }
    if(m>=savem){ /* accept */ }
    else { clear_state(); int i; for(i=0;i<savem;i++) addv(save[i]); }
    validate("post");
    if(m>bestm){ bestm=m; memcpy(best,path,sizeof(int)*m); save_best(outfn); fprintf(stderr,"it %ld best %d t=%.1f\n",iters,bestm,now()-t0); }
    if(rnd(20000)==0){ clear_state(); int i; for(i=0;i<bestm;i++) addv(best[i]); }
  }
  save_best(outfn);
  fprintf(stderr,"final %d iters %ld\n",bestm,iters);
  return 0;
}
