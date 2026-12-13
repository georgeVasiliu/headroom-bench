#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N 504
static int nb[N][6]; static int ax[N][6]; static int dr[N][6];
static int in[N], cnt[N], path[N], L;
static int best[N], bestlen;
static unsigned long long rs;
static double tlimit; static struct timespec t0;
static int zc; static long long nodes, budget;
static double wstr, wfwd; static int randk;

static inline unsigned rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>16); }
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return (t.tv_sec-t0.tv_sec)+1e-9*(t.tv_nsec-t0.tv_nsec); }
static inline int idx(int x,int y,int z){ return (x*NY+y)*NZ+z; }
static void build(void){
  int x,y,z;
  for(x=0;x<NX;x++)for(y=0;y<NY;y++)for(z=0;z<NZ;z++){
    int v=idx(x,y,z),m=0;
    nb[v][m]=idx((x+1)%NX,y,z); ax[v][m]=0; dr[v][m]=1; m++;
    nb[v][m]=idx((x+NX-1)%NX,y,z); ax[v][m]=0; dr[v][m]=-1; m++;
    nb[v][m]=idx(x,(y+1)%NY,z); ax[v][m]=1; dr[v][m]=1; m++;
    nb[v][m]=idx(x,(y+NY-1)%NY,z); ax[v][m]=1; dr[v][m]=-1; m++;
    nb[v][m]=idx(x,y,(z+1)%NZ); ax[v][m]=2; dr[v][m]=1; m++;
    nb[v][m]=idx(x,y,(z+NZ-1)%NZ); ax[v][m]=2; dr[v][m]=-1; m++;
  }
}
static inline void addv(int w){
  in[w]=1; if(cnt[w]==0) zc--;
  for(int i=0;i<6;i++){ int v=nb[w][i]; if(cnt[v]==0) zc--; cnt[v]++; }
  path[L++]=w;
}
static inline void remv(void){
  int w=path[--L]; in[w]=0;
  for(int i=0;i<6;i++){ int v=nb[w][i]; cnt[v]--; if(cnt[v]==0) zc++; }
  if(cnt[w]==0) zc++;
}
static void reset(void){ memset(in,0,sizeof(in)); memset(cnt,0,sizeof(cnt)); L=0; zc=N; }
static void savebest(void){
  FILE*f=fopen("/work/best.txt","w");
  for(int i=0;i<bestlen;i++){ int v=best[i]; int x=v/(NY*NZ), r=v%(NY*NZ), y=r/NZ, z=r%NZ; fprintf(f,"%d %d %d\n",x,y,z); }
  fclose(f);
}
static inline int onward(int w){
  int c=0; for(int i=0;i<6;i++){ int v=nb[w][i]; if(!in[v] && cnt[v]==0) c++; } return c;
}
/* score for candidate at index i of neighbor list of u */
static double scoreof(int u,int i){
  int w=nb[u][i];
  double s = wfwd*onward(w);
  if(L>=2){
    int p=path[L-2];
    /* find direction from p to u */
    int a=-1,d=0;
    for(int k=0;k<6;k++) if(nb[p][k]==u){ a=ax[p][k]; d=dr[p][k]; break; }
    if(a==ax[u][i] && d==dr[u][i]) s += wstr;
  }
  if(randk) s += (double)(rnd()%1000)/1000.0*randk;
  return s;
}
static void greedy(void){
  while(1){
    int u=path[L-1], besti=-1; double bs=-1e9;
    for(int i=0;i<6;i++){ int w=nb[u][i]; if(!in[w] && cnt[w]==1){ double s=scoreof(u,i); if(s>bs){bs=s;besti=i;} } }
    if(besti<0){ if(L>bestlen){ bestlen=L; memcpy(best,path,sizeof(int)*L); savebest(); } return; }
    addv(nb[u][besti]);
  }
}
static void dfs(void){
  if(L>bestlen){ bestlen=L; memcpy(best,path,sizeof(int)*L); savebest(); }
  if(nodes>budget) return;
  if(L+1+zc <= bestlen) return;
  int u=path[L-1];
  int cand[6], ci[6], ncn=0;
  double sc[6];
  for(int i=0;i<6;i++){ int w=nb[u][i]; if(!in[w] && cnt[w]==1){ cand[ncn]=w; ci[ncn]=i; sc[ncn]=scoreof(u,i); ncn++; } }
  if(!ncn) return;
  for(int i=1;i<ncn;i++){ int c=cand[i], cc=ci[i]; double s=sc[i]; int j=i-1;
    while(j>=0 && sc[j]<s){ cand[j+1]=cand[j]; ci[j+1]=ci[j]; sc[j+1]=sc[j]; j--; }
    cand[j+1]=c; ci[j+1]=cc; sc[j+1]=s; }
  for(int i=0;i<ncn;i++){ addv(cand[i]); nodes++; dfs(); remv(); if(nodes>budget) return; }
}
int main(int argc,char**argv){
  unsigned seed=argc>1?(unsigned)strtoul(argv[1],0,10):1;
  tlimit=argc>2?atof(argv[2]):5.0;
  wstr=argc>3?atof(argv[3]):0.0;
  wfwd=argc>4?atof(argv[4]):1.0;
  randk=argc>5?atoi(argv[5]):0;
  budget=argc>6?atoll(argv[6]):0;
  rs=seed*2654435761ULL+88172645463325252ULL; if(!rs) rs=1;
  build(); bestlen=0; reset(); clock_gettime(CLOCK_MONOTONIC,&t0);
  long long it=0;
  while(now()<tlimit){
    reset(); addv(rnd()%N);
    if(budget<=0) greedy(); else { nodes=0; dfs(); }
    it++;
  }
  fprintf(stderr,"best %d iters %lld\n",bestlen,it);
  savebest(); return 0;
}
