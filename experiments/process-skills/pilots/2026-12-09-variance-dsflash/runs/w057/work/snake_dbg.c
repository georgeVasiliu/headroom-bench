#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define NV (NX*NY*NZ)

static int nbr[NV][6];

static unsigned long long rngstate = 88172645463325252ULL;
static inline unsigned long long xrand(void){ rngstate ^= rngstate<<13; rngstate ^= rngstate>>7; rngstate ^= rngstate<<17; return rngstate; }
static inline int rnd(int n){ return (int)(xrand() % (unsigned)n); }
static inline double rndd(void){ return (double)(xrand()>>11) * (1.0/9007199254740992.0); }

static int path[NV], pos[NV], cnt[NV], m;
static int best[NV], bestm;
static int save[NV], savem;

static void init_graph(void){
  int x,y,z;
  for(z=0;z<NZ;z++)for(y=0;y<NY;y++)for(x=0;x<NX;x++){
    int v = x + NX*(y + NY*z);
    int t=0;
    nbr[v][t++] = ((x+1)%NX) + NX*(y + NY*z);
    nbr[v][t++] = ((x+NX-1)%NX) + NX*(y + NY*z);
    nbr[v][t++] = x + NX*(((y+1)%NY) + NY*z);
    nbr[v][t++] = x + NX*(((y+NY-1)%NY) + NY*z);
    nbr[v][t++] = x + NX*(y + NY*((z+1)%NZ));
    nbr[v][t++] = x + NX*(y + NY*((z+NZ-1)%NZ));
  }
}

static inline void addv(int v){
  path[m]=v; pos[v]=m; m++;
  int k; for(k=0;k<6;k++) cnt[nbr[v][k]]++;
}
static inline void popv(void){
  int v=path[--m]; pos[v]=-1;
  int k; for(k=0;k<6;k++) cnt[nbr[v][k]]--;
}

static void reverse_path(void){
  int i; for(i=0;i<m;i++){ path[i]=path[m-1-i]; }
  for(i=0;i<m;i++) pos[path[i]]=i;
}

/* score: number of free neighbours w of u with cnt[w]==0 (future extension options) */
static inline int score_of(int u){
  int s=0,k; for(k=0;k<6;k++){ int w=nbr[u][k]; if(pos[w]<0 && cnt[w]==0) s++; }
  return s;
}


static void check_state(const char*where){
  int i,k; int seen[NV]; memset(seen,0,sizeof(seen));
  for(i=0;i<m;i++){ if(seen[path[i]]){ fprintf(stderr,"DUP at %d in %s\n",i,where); exit(1);} seen[path[i]]=1; if(pos[path[i]]!=i){fprintf(stderr,"POS bad %s i=%d v=%d pos=%d m=%d\n",where,i,path[i],pos[path[i]],m);exit(1);} }
  int c2[NV]; memset(c2,0,sizeof(c2));
  for(i=0;i<m;i++){ for(k=0;k<6;k++) c2[nbr[path[i]][k]]++; }
  for(i=0;i<NV;i++) if(c2[i]!=cnt[i]){ fprintf(stderr,"CNT bad %d %s\n",i,where); exit(1);}
}

static double greedy_bias = 0.75;

static void greedy_extend(void){
  int cand[6];
  for(;;){
    int e = path[m-1];
    int nc=0,k;
    for(k=0;k<6;k++){ int u=nbr[e][k]; if(pos[u]<0 && cnt[u]==1) cand[nc++]=u; }
    if(nc==0) break;
    int pick;
    if(nc==1) pick=cand[0];
    else if(rndd() < greedy_bias){
      int bi=0,bs=-1;
      for(k=0;k<nc;k++){ int s=score_of(cand[k]); if(s>bs){bs=s;bi=k;} }
      pick=cand[bi];
    } else pick=cand[rnd(nc)];
    addv(pick);
  }
}

static void save_best(const char*fn){
  FILE*f=fopen(fn,"w");
  int i;
  for(i=0;i<bestm;i++){
    int v=best[i];
    int z=v/(NX*NY), r=v%(NX*NY), y=r/NX, x=r%NX;
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
}

static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

int main(int argc,char**argv){
  init_graph();
  double tlim = (argc>1)? atof(argv[1]) : 10.0;
  if(argc>2) rngstate ^= (unsigned long long)atoi(argv[2])*0x9E3779B97F4A7C15ULL;
  if(argc>3) greedy_bias = atof(argv[3]);
  const char*outfn = (argc>4)? argv[4] : "best.txt";
  double t0=now();
  bestm=0;
  long iters=0;
  /* initial solution */
  while(now()-t0 < tlim){
    /* restart */
    memset(pos,-1,sizeof(pos)); memset(cnt,0,sizeof(cnt)); m=0;
    int s=rnd(NV);
    addv(s);
    greedy_extend();
    if(m>bestm){ bestm=m; memcpy(best,path,m*sizeof(int)); save_best(outfn); fprintf(stderr,"init best %d\n",bestm); }
    while(now()-t0 < tlim){
      iters++;
      memcpy(save,path,m*sizeof(int)); savem=m;
      /* perturbation size: geometric-ish */
      int k;
      double r=rndd();
      if(r<0.60) k=1+rnd(4);
      else if(r<0.85) k=5+rnd(10);
      else if(r<0.97) k=15+rnd(25);
      else k=40+rnd(60);
      if(savem<2) { if(now()-t0>=tlim) break; continue; }
      if(k>=savem) k=savem-1;
      if(k<1) k=1;
      { int i; for(i=0;i<k;i++) popv(); }
      if(rnd(2)) reverse_path();
      greedy_extend();
      if(m>=savem){
        /* accept */
      } else {
        /* restore */
        memset(pos,-1,sizeof(pos)); memset(cnt,0,sizeof(cnt)); m=0;
        int i; for(i=0;i<savem;i++) addv(save[i]);
      }
      check_state("post");
      if(m>bestm){
        bestm=m; memcpy(best,path,m*sizeof(int)); save_best(outfn);
        fprintf(stderr,"iter %ld best %d  t=%.1f\n",iters,bestm,now()-t0);
      }
      /* occasionally restore best as current */
      if(rnd(5000)==0){
        memset(pos,-1,sizeof(pos)); memset(cnt,0,sizeof(cnt)); m=0;
        int i; for(i=0;i<bestm;i++) addv(best[i]);
      }
      if((iters & 0xFFFFF)==0 && now()-t0>=tlim) break;
    }
  }
  save_best(outfn);
  fprintf(stderr,"final best %d iters %ld\n",bestm,iters);
  return 0;
}
