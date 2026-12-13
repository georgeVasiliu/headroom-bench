#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)

static int adj[N][6];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>32); }
static inline int vid(int x,int y,int z){ return (x*NY+y)*NZ+z; }

typedef struct { unsigned char inpath[N]; short bc[N]; int path[N]; int len, avail; } State;
static State *pool, *next_pool;
static int best[N], blen;

static void build(void){
  int x,y,z;
  for(x=0;x<NX;x++)for(y=0;y<NY;y++)for(z=0;z<NZ;z++){
    int v=vid(x,y,z), c=0;
    adj[v][c++]=vid((x+1)%NX,y,z); adj[v][c++]=vid((x+NX-1)%NX,y,z);
    adj[v][c++]=vid(x,(y+1)%NY,z); adj[v][c++]=vid(x,(y+NY-1)%NY,z);
    adj[v][c++]=vid(x,y,(z+1)%NZ); adj[v][c++]=vid(x,y,(z+NZ-1)%NZ);
  }
}
static void savebest(const char *fn){
  FILE *f=fopen(fn,"w"); int i;
  for(i=0;i<blen;i++){ int v=best[i]; int z=v%NZ,t=v/NZ,y=t%NY,x=t/NY; fprintf(f,"%d %d %d\n",x,y,z); }
  fclose(f);
}
static inline void addv(State*s,int v){ int i; s->inpath[v]=1; if(s->bc[v]==0) s->avail--;
  for(i=0;i<6;i++){ int u=adj[v][i]; if(s->bc[u]==0) s->avail--; s->bc[u]++; } }

int main(int argc,char**argv){
  double tl=argc>1?atof(argv[1]):10.0;
  int W=argc>2?atoi(argv[2]):300;
  int seed=argc>3?atoi(argv[3]):1;
  rs^=(unsigned long long)seed*2654435761u;
  build();
  pool=malloc(sizeof(State)*W*6+1024);
  next_pool=malloc(sizeof(State)*W*6+1024);
  clock_t t0=clock();
  blen=0;
  int ncur=1;
  State *cur=pool, *nxt=next_pool;
  /* init: W states with distinct random starts */
  ncur=W;
  { int i; for(i=0;i<W;i++){
      State*s=&cur[i]; memset(s->inpath,0,N); memset(s->bc,0,sizeof(short)*N);
      s->avail=N; s->len=0;
      int st=rnd()%N; addv(s,st); s->path[s->len++]=st;
  }}
  long long levels=0;
  while(ncur>0 && (double)(clock()-t0)/CLOCKS_PER_SEC<tl){
    int nc=0, i;
    levels++;
    /* record best */
    for(i=0;i<ncur;i++) if(cur[i].len>blen){ blen=cur[i].len; memcpy(best,cur[i].path,sizeof(int)*blen); }
    if(blen>=N) break;
    for(i=0;i<ncur;i++){
      State*s=&cur[i]; int v=s->path[s->len-1], k;
      for(k=0;k<6;k++){ int u=adj[v][k];
        if(!s->inpath[u] && s->bc[u]==1){
          State*c=&nxt[nc]; memcpy(c,s,sizeof(State));
          addv(c,u); c->path[c->len++]=u; nc++;
          if(nc>=W*6) break;
        }
      }
      if(nc>=W*6) break;
    }
    if(nc==0) break;
    /* select top W by avail */
    if(nc>W){
      /* partial selection: simple approach - pick threshold by sampling */
      int lo=0,hi=N, mid;
      int target=W;
      /* count-based binary search on avail */
      while(lo<hi){
        mid=(lo+hi+1)/2; int cnt=0,j;
        for(j=0;j<nc;j++) if(nxt[j].avail>=mid) cnt++;
        if(cnt>=target) lo=mid; else hi=mid-1;
      }
      int thr=lo, j, m2=0;
      for(j=0;j<nc && m2<W;j++) if(nxt[j].avail>=thr){ if(m2!=j) nxt[m2]=nxt[j]; m2++; }
      /* if fewer than W, fill with others */
      if(m2<W){ for(j=0;j<nc&&m2<W;j++) if(nxt[j].avail<thr){ nxt[m2]=nxt[j]; m2++; } }
      nc=m2;
    }
    /* shuffle to randomize ties */
    { int j; for(j=nc-1;j>0;j--){ int k2=rnd()%(unsigned)(j+1); State tmp=nxt[j]; nxt[j]=nxt[k2]; nxt[k2]=tmp; } }
    { State*t=cur; cur=nxt; nxt=t; }
    ncur=nc;
  }
  printf("best=%d levels=%lld\n",blen,levels);
  savebest("/work/best.txt");
  return 0;
}
