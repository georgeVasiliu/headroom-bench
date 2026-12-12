#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)
#define B (N+1)
typedef struct {
  unsigned char buf[B];
  short h;
  short len;
  short pos[N];
  unsigned char cnt[N];
} State;
int nb[N][6];
int bestlen=0; int best[N];
unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long xr(){rngstate^=rngstate<<13;rngstate^=rngstate>>7;rngstate^=rngstate<<17;return rngstate;}
static inline int rnd(int n){return (int)(xr()%(unsigned)n);}
static inline int idx(int x,int y,int z){return (x*NY+y)*NZ+z;}
static inline void coords(int v,int*c){int z=v%NZ; int t=v/NZ; int y=t%NY; int x=t/NY; c[0]=x;c[1]=y;c[2]=z;}
static inline int getp(State*s,int i){return s->buf[(s->h+i)%B];}
static inline void addfront(State*s,int w){s->h=(s->h-1+B)%B;s->buf[s->h]=w;s->pos[w]=1; /* mark? */ for(int i=0;i<6;i++)s->cnt[nb[w][i]]++;s->len++;}
static inline void addback(State*s,int w){int t=(s->h+s->len)%B;s->buf[t]=w;s->pos[w]=1;for(int i=0;i<6;i++)s->cnt[nb[w][i]]++;s->len++;}
// pos: use 1 if in path else 0? We need membership only. Store char inpath[N] separate? use pos as inpath.
// redefine pos to inpath bytes
void st_init(State*s,int start){memset(s,0,sizeof(State));s->h=0;s->len=0;s->buf[0]=start;s->h=0;s->len=1;s->pos[start]=1;for(int i=0;i<6;i++)s->cnt[nb[start][i]]++;}
int candlist(State*s,int e,int*out){int k=0;for(int i=0;i<6;i++){int w=nb[e][i];if(!s->pos[w]&&s->cnt[w]==1)out[k++]=w;}return k;}
double score(State*s){
  int e0=getp(s,0),e1=getp(s,s->len-1);
  int c0[6],c1[6];
  int k0=candlist(s,e0,c0),k1=candlist(s,e1,c1);
  // heuristic: immediate options + number of free vertices with cnt 0 adjacent to endpoint? 
  // also penalize blocked free vertices? use count of free vertices with cnt==0 among neighbors of path? too costly.
  return 4.0*(k0+k1);
}
State *cur,*nxt;
int W=1000;
int cmp(const void*a,const void*b){double x=*(double*)a,y=*(double*)b;return x<y?-1:(x>y?1:0);}
int main(int argc,char**argv){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=idx(x,y,z),k=0;
    nb[v][k++]=idx((x+1)%NX,y,z);nb[v][k++]=idx((x+NX-1)%NX,y,z);
    nb[v][k++]=idx(x,(y+1)%NY,z);nb[v][k++]=idx(x,(y+NY-1)%NY,z);
    nb[v][k++]=idx(x,y,(z+1)%NZ);nb[v][k++]=idx(x,y,(z+NZ-1)%NZ);
  }
  double secs=argc>1?atof(argv[1]):20.0;
  W=argc>2?atoi(argv[2]):1000;
  rngstate^=(unsigned long long)time(NULL)*1000003ULL;
  cur=malloc(sizeof(State)*W); nxt=malloc(sizeof(State)*W*6);
  int *scores=malloc(sizeof(double)*W*6);
  clock_t t0=clock();
  int run=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<secs){
    run++;
    int start=rnd(N);
    st_init(&cur[0],start);
    int nc=1;
    for(int d=1; d<N; d++){
      int m=0;
      for(int si=0;si<nc;si++){
        State*s=&cur[si];
        int e0=getp(s,0),e1=getp(s,s->len-1);
        int c0[6],c1[6];
        int k0=candlist(s,e0,c0),k1=candlist(s,e1,c1);
        for(int j=0;j<k0;j++){
          if(m>=W*6) break;
          nxt[m]=*s; addfront(&nxt[m],c0[j]); m++;
        }
        for(int j=0;j<k1;j++){
          if(m>=W*6) break;
          nxt[m]=*s; addback(&nxt[m],c1[j]); m++;
        }
        if(m>=W*6) break;
      }
      if(m==0) break;
      // score and select top W
      // simple: compute scores, partial select
      for(int i=0;i<m;i++) scores[i]=score(&nxt[i]) + (rnd(1000)*1e-6);
      // selection sort top W (W up to 1000, m up to 6000 -> 6M ops per depth, okay)
      int take = m<W?m:W;
      for(int i=0;i<take;i++){
        int bi=i;
        for(int j=i+1;j<m;j++) if(scores[j]>scores[bi]) bi=j;
        if(bi!=i){double ts=scores[i];scores[i]=scores[bi];scores[bi]=ts;State tmp=nxt[i];nxt[i]=nxt[bi];nxt[bi]=tmp;}
      }
      // swap cur and nxt: copy top W
      // instead of swap pointers, copy
      for(int i=0;i<take;i++) cur[i]=nxt[i];
      nc=take;
      if(nc==0) break;
    }
    // find best in cur
    for(int i=0;i<nc;i++){
      if(cur[i].len>bestlen){
        bestlen=cur[i].len;memcpy(best,cur[i].buf,sizeof(int)*0);
        // extract
        for(int j=0;j<bestlen;j++) best[j]=getp(&cur[i],j);
        FILE*f=fopen("/work/best_beam.txt","w");for(int j=0;j<bestlen;j++){int c[3];coords(best[j],c);fprintf(f,"%d %d %d\n",c[0],c[1],c[2]);}fclose(f);
        fprintf(stderr,"beam best %d (run %d)\n",bestlen,run);
      }
    }
  }
  return 0;
}
