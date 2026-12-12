#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)

static int nb[N][6];
static inline int vidx(int x,int y,int z){return (x*NY+y)*NZ+z;}

static unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long xr(void){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate;}
static inline int rnd(int n){ return (int)(xr()%(unsigned long long)n); }
static inline double rndd(void){ return (double)(xr()>>11)*(1.0/9007199254740992.0); }

static int inpath[N], cnt[N], P[2*N], lo, hi;
static int s_inpath[N], s_cnt[N], s_P[2*N], s_lo, s_hi;
static int bestP[N], bestlen=0;
static int locP[N], locLen;
static long long nodesLeft, nodesUsed;

static void clear_all(void){ memset(inpath,0,sizeof(inpath)); memset(cnt,0,sizeof(cnt)); lo=hi=N; }
static inline void add_vertex(int v,int front){
  inpath[v]=1;
  for(int j=0;j<6;j++) cnt[nb[v][j]]++;
  if(front) P[--lo]=v; else P[hi++]=v;
}
static inline void remove_back(void){ int v=P[hi-1]; inpath[v]=0; for(int j=0;j<6;j++) cnt[nb[v][j]]--; hi--; }
static inline void remove_front(void){ int v=P[lo]; inpath[v]=0; for(int j=0;j<6;j++) cnt[nb[v][j]]--; lo++; }

static int JIT=8, LOOK=1;

static void save_best(void){
  memcpy(bestP,P+lo,(hi-lo)*sizeof(int));
  bestlen=hi-lo;
  FILE*f=fopen("best.tmp","w");
  for(int i=0;i<bestlen;i++){
    int v=bestP[i]; int z=v%NZ; int y=(v/NZ)%NY; int x=v/(NZ*NY);
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f); rename("best.tmp","best.txt");
}

typedef struct { int v; int front; int key; } Cand;

static inline int onward(int v){
  int o=0;
  for(int j=0;j<6;j++){ int w=nb[v][j]; if(!inpath[w]&&cnt[w]==0) o++; }
  return o;
}

static void dfs(void){
  int len=hi-lo;
  if(len>locLen){ locLen=len; memcpy(locP,P+lo,len*sizeof(int)); }
  if(len>bestlen) save_best();
  if(nodesLeft<=0) return;
  nodesLeft--; nodesUsed++;
  Cand cd[12]; int nc=0;
  int u=P[lo];
  for(int i=0;i<6;i++){int v=nb[u][i]; if(!inpath[v]&&cnt[v]==1){ cd[nc].v=v; cd[nc].front=1; nc++; }}
  u=P[hi-1];
  for(int i=0;i<6;i++){int v=nb[u][i]; if(!inpath[v]&&cnt[v]==1){ cd[nc].v=v; cd[nc].front=0; nc++; }}
  if(nc==0) return;
  for(int i=0;i<nc;i++) cd[i].key = onward(cd[i].v)*JIT + rnd(JIT);
  for(int i=1;i<nc;i++){ Cand t=cd[i]; int j=i-1; while(j>=0&&cd[j].key>t.key){cd[j+1]=cd[j];j--;} cd[j+1]=t; }
  for(int i=0;i<nc;i++){
    if(cd[i].front){ add_vertex(cd[i].v,1); dfs(); remove_front(); }
    else { add_vertex(cd[i].v,0); dfs(); remove_back(); }
    if(nodesLeft<=0) return;
  }
}

static void save_snapshot(void){
  memcpy(s_inpath,inpath,sizeof(inpath)); memcpy(s_cnt,cnt,sizeof(cnt));
  s_lo=lo; s_hi=hi; memcpy(s_P+lo,P+lo,(hi-lo)*sizeof(int));
}
static void restore_snapshot(void){
  memcpy(inpath,s_inpath,sizeof(inpath)); memcpy(cnt,s_cnt,sizeof(cnt));
  lo=s_lo; hi=s_hi; memcpy(P+lo,s_P+lo,(hi-lo)*sizeof(int));
}
static void load_path(int *arr,int n){ clear_all(); for(int i=0;i<n;i++) add_vertex(arr[i],0); }

int main(int argc,char**argv){
  double timelimit = argc>1?atof(argv[1]):10.0;
  int seed = argc>2?atoi(argv[2]):1;
  int bmin = argc>3?atoi(argv[3]):200;
  int bmax = argc>4?atoi(argv[4]):4000;
  int truncmax = argc>5?atoi(argv[5]):120;
  int pwin = argc>6?atoi(argv[6]):10;    /* percent window/restart move */
  int acc1 = argc>7?atoi(argv[7]):10;    /* percent accept len-1 */
  JIT = argc>8?atoi(argv[8]):8;
  rngstate ^= (unsigned long long)seed*2654435761ULL + 1234567ULL;
  for(int t=0;t<1000;t++) xr();
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=vidx(x,y,z); int k=0;
    nb[v][k++]=vidx((x+1)%NX,y,z); nb[v][k++]=vidx((x+NX-1)%NX,y,z);
    nb[v][k++]=vidx(x,(y+1)%NY,z); nb[v][k++]=vidx(x,(y+NY-1)%NY,z);
    nb[v][k++]=vidx(x,y,(z+1)%NZ); nb[v][k++]=vidx(x,y,(z+NZ-1)%NZ);
  }
  clock_t t0=clock();
  long long iter=0;
  int curlen=0;
  clear_all(); add_vertex(rnd(N),0);
  nodesLeft=bmax*50; locLen=0; dfs();
  load_path(locP,locLen); curlen=locLen;
  while(1){
    if((iter&255)==0){
      if(((double)(clock()-t0))/CLOCKS_PER_SEC>timelimit) break;
    }
    iter++;
    save_snapshot();
    int choice=rnd(100);
    if(choice<100-pwin){
      int maxk=curlen-1; if(maxk>truncmax)maxk=truncmax;
      int k=1+rnd(maxk);
      if(rnd(2)){ for(int i=0;i<k;i++) remove_back(); } else { for(int i=0;i<k;i++) remove_front(); }
    } else {
      if(rnd(2)==0){ clear_all(); add_vertex(rnd(N),0); }
      else {
        int L=curlen; int wlen=1+rnd(L-1>0?L-1:1); int st=rnd(L-wlen+1);
        int tmp[N]; memcpy(tmp,P+lo+st,wlen*sizeof(int)); load_path(tmp,wlen);
      }
    }
    nodesLeft = bmin + rnd(bmax-bmin+1);
    locLen=hi-lo; memcpy(locP,P+lo,locLen*sizeof(int));
    dfs();
    int newlen=locLen;
    load_path(locP,newlen);
    if(newlen>=curlen) curlen=newlen;
    else if(newlen==curlen-1 && rnd(100)<acc1) curlen=newlen;
    else restore_snapshot();
    if((iter&65535)==0) fprintf(stderr,"iter=%lld best=%d cur=%d nodes=%lld t=%.2f\n",iter,bestlen,curlen,nodesUsed,((double)(clock()-t0))/CLOCKS_PER_SEC);
  }
  fprintf(stderr,"DONE iter=%lld best=%d nodes=%lld t=%.2f\n",iter,bestlen,nodesUsed,((double)(clock()-t0))/CLOCKS_PER_SEC);
  printf("%d\n",bestlen);
  return 0;
}
