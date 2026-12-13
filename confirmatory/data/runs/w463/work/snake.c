#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define NV 504

int nb[NV][6];
int used[NV];
int cnt[NV];
int freeCount;
int path[NV];
int best = 0;
int bestpath[NV];
unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int ri(int n){ return (int)(rnd()%(unsigned long long)n); }

long long nodes = 0;
double tlimit;

static double nowt(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec + 1e-9*ts.tv_nsec; }

int vid(int x,int y,int z){ return (x*NY+y)*NZ+z; }

void init_nb(void){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=vid(x,y,z), k=0;
    nb[v][k++]=vid((x+1)%NX,y,z); nb[v][k++]=vid((x+NX-1)%NX,y,z);
    nb[v][k++]=vid(x,(y+1)%NY,z); nb[v][k++]=vid(x,(y+NY-1)%NY,z);
    nb[v][k++]=vid(x,y,(z+1)%NZ); nb[v][k++]=vid(x,y,(z+NZ-1)%NZ);
  }
}

void save_best(int m){
  FILE*f=fopen("/work/best.txt","w");
  for(int i=0;i<m;i++){
    int v=bestpath[i]; int z=v%NZ; int t=v/NZ; int y=t%NY; int x=t/NY;
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
}

void addv(int w){ used[w]=1; for(int i=0;i<6;i++){int u=nb[w][i]; if(!used[u]){ if(cnt[u]==0) freeCount--; cnt[u]++; }} }
void remv(int w){ used[w]=0; for(int i=0;i<6;i++){int u=nb[w][i]; if(!used[u]){ cnt[u]--; if(cnt[u]==0) freeCount++; }} }

double deadline;
int heur = 0;   /* 0 = fewest free-neighbors first, 1 = most first */
int randpert = 0;

long long nodecap = 0;
void dfs(int m){
  if((++nodes & 0x3FFF)==0){
    if(nowt() > deadline) return;
  }
  if(nodes > nodecap) return;
  if(m>best){ best=m; memcpy(bestpath,path,sizeof(int)*m); save_best(m); }
  int v=path[m-1];
  int cand[6], nc=0;
  for(int i=0;i<6;i++){ int u=nb[v][i]; if(!used[u] && cnt[u]==1) cand[nc++]=u; }
  if(nc==0) return;
  if(m+1+freeCount <= best) return;
  int sc[6];
  for(int i=0;i<nc;i++){ int u=cand[i]; int s=0; for(int j=0;j<6;j++){int w=nb[u][j]; if(!used[w] && cnt[w]==0) s++;} sc[i]=s; }
  if(heur==0){
    for(int i=1;i<nc;i++){int c=cand[i],s=sc[i],j=i-1; while(j>=0 && (sc[j]>s)){cand[j+1]=cand[j];sc[j+1]=sc[j];j--;} cand[j+1]=c;sc[j+1]=s;}
  } else {
    for(int i=1;i<nc;i++){int c=cand[i],s=sc[i],j=i-1; while(j>=0 && (sc[j]<s)){cand[j+1]=cand[j];sc[j+1]=sc[j];j--;} cand[j+1]=c;sc[j+1]=s;}
  }
  if(randpert){
    /* random swap among equal-ish */
    for(int i=nc-1;i>0;i--){ if((rnd()%4)==0){ int j=ri(i+1); int t=cand[i];cand[i]=cand[j];cand[j]=t; int q=sc[i];sc[i]=sc[j];sc[j]=q; } }
  }
  for(int i=0;i<nc;i++){
    int u=cand[i];
    addv(u); path[m]=u;
    dfs(m+1);
    remv(u);
    if(nowt() > deadline) return;
  }
}

int main(int argc,char**argv){
  double tmax = argc>1? atof(argv[1]) : 30.0;
  rs = argc>2? (unsigned long long)atoll(argv[2]) : 12345ULL;
  rs = rs*2862933555777941757ULL + 3037000493ULL;
  heur = argc>3? atoi(argv[3]) : 0;
  randpert = argc>4? atoi(argv[4]) : 1;
  init_nb();
  deadline = nowt() + tmax;
  long long percap = argc>5? atoll(argv[5]) : 2000000LL;
  long long restarts=0;
  int firststep_opts[3] = { vid(1,0,0), vid(0,1,0), vid(0,0,1) };
  while(nowt() < deadline){
    int start = vid(0,0,0);
    memset(used,0,sizeof(used));
    memset(cnt,0,sizeof(cnt));
    freeCount = NV;
    path[0]=start;
    used[start]=1;
    for(int i=0;i<6;i++){ int u=nb[start][i]; if(cnt[u]==0) freeCount--; cnt[u]++; }
    /* pick first step */
    int fs = firststep_opts[ri(3)];
    /* first step must be free-ish: cnt[fs]==1 */
    if(used[fs]||cnt[fs]!=1){ restarts++; continue; }
    addv(fs); path[1]=fs;
    nodecap = nodes + percap;
    dfs(2);
    remv(fs);
    restarts++;
  }
  fprintf(stderr,"best=%d nodes=%lld restarts=%lld time=%.1f\n",best,nodes,restarts,tmax);
  return 0;
}
