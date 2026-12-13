#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N 504
#define BUF 1200
#define HALF 600

int nb[N][6];
int used[N], cnt[N];
int buf[BUF], lo, hi;

unsigned long long rs;
static inline unsigned long long xr(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int n){ return (int)(xr()%(unsigned long long)n); }

static inline void addv(int v){ used[v]=1; for(int i=0;i<6;i++) cnt[nb[v][i]]++; }
static inline void remv(int v){ used[v]=0; for(int i=0;i<6;i++) cnt[nb[v][i]]--; }

static inline int cands(int u, int *out){
  int c=0;
  for(int i=0;i<6;i++){int v=nb[u][i]; if(!used[v] && cnt[v]==1) out[c++]=v;}
  return c;
}
static inline int wscore(int v){
  int s=0;
  for(int i=0;i<6;i++){int w=nb[v][i]; if(!used[w] && cnt[w]==0) s++;}
  return s;
}

/* grow greedily from current state; noisy = percent random choice */
static void greedy(int noisy){
  for(;;){
    int ct[6], ch[6];
    int nct = cands(buf[hi-1], ct);
    int nch = cands(buf[lo], ch);
    if(nct==0 && nch==0) break;
    int end;
    if(nct==0) end=1; else if(nch==0) end=0;
    else {
      if(rnd(2)==0) end = (nct<=nch)?0:1; else end=(nct<nch)?0:1;
    }
    int *cl = end?ch:ct; int nc = end?nch:nct;
    int bestv=cl[0], bests=wscore(cl[0]);
    for(int i=1;i<nc;i++){int s=wscore(cl[i]); if(s<bests || (s==bests && rnd(2)==0)){bests=s;bestv=cl[i];}}
    if(noisy && rnd(100)<noisy){ bestv = cl[rnd(nc)]; }
    addv(bestv);
    if(end==0) buf[hi++]=bestv; else buf[--lo]=bestv;
  }
}

int bestbuf[BUF], bestlo, besthi;
int bestlen=0;

static void savebest(const char*path){
  FILE*f=fopen(path,"w");
  for(int i=0;i<bestlen;i++){
    int id=bestbuf[i];
    int x=id/(NY*NZ), r=id%(NY*NZ), y=r/NZ, z=r%NZ;
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
}

static double now(){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

int main(int argc,char**argv){
  double tlimit = argc>1? atof(argv[1]) : 30.0;
  rs = argc>2? strtoull(argv[2],0,10) : 123456789ULL;
  if(!rs) rs=1;
  /* build graph */
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int id=(x*NY+y)*NZ+z; int k=0;
    nb[id][k++]=(((x+1)%NX)*NY+y)*NZ+z;
    nb[id][k++]=(((x+NX-1)%NX)*NY+y)*NZ+z;
    nb[id][k++]=(x*NY+(y+1)%NY)*NZ+z;
    nb[id][k++]=(x*NY+(y+NY-1)%NY)*NZ+z;
    nb[id][k++]=(x*NY+y)*NZ+(z+1)%NZ;
    nb[id][k++]=(x*NY+y)*NZ+(z+NZ-1)%NZ;
  }
  double t0=now();
  long long iter=0;
  int noisy = 8;
  int K = 40;
  while(now()-t0 < tlimit){
    /* start: from best prefix (mostly) or fresh random */
    int doFresh = (bestlen==0) || (rnd(100)<10);
    if(doFresh){
      memset(used,0,sizeof used); memset(cnt,0,sizeof cnt);
      lo=hi=HALF;
      int v=rnd(N); addv(v); buf[hi++]=v;
      greedy(noisy);
    } else {
      /* keep a random prefix of the best path */
      int bl = besthi-bestlo;
      int keep = bl - rnd(K+1);
      if(keep<1) keep=1;
      memset(used,0,sizeof used); memset(cnt,0,sizeof cnt);
      lo=hi=HALF;
      for(int i=0;i<keep;i++){ int v=bestbuf[bestlo+i]; addv(v); buf[hi++]=v; }
      greedy(noisy);
    }
    int len = hi-lo;
    if(len>bestlen){
      bestlen=len; bestlo=lo; besthi=hi;
      memcpy(bestbuf,buf+lo,(hi-lo)*sizeof(int));
      bestlo=0; besthi=len;
      savebest("/work/best.txt");
      fprintf(stderr,"iter %lld len %d t %.2f\n",iter,bestlen,now()-t0);
    }
    iter++;
  }
  fprintf(stderr,"done iters %lld best %d\n",iter,bestlen);
  savebest("/work/best.txt");
  return 0;
}
