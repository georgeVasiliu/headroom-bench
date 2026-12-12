#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N 504
#define MAXC 8

static int nb[N][6];
static int bestpath[N], bestlen=0;
static clock_t t0;
static unsigned char scnt[N], sinp[N];
static int rpath[N];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>32); }

typedef struct { unsigned char cnt[N]; unsigned char inp[N]; int end; int len; int *path; int score; } State;

static void savebest(const char*fn){
  FILE*f=fopen(fn,"w"); if(!f)return;
  for(int i=0;i<bestlen;i++){int v=bestpath[i];int z=v%NZ;int t=v/NZ;int y=t%NY;int x=t/NY;fprintf(f,"%d %d %d\n",x,y,z);}
  fclose(f);
}
static void build(void){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=(x*NY+y)*NZ+z; int k=0;
    nb[v][k++]=(((x+1)%NX)*NY+y)*NZ+z;
    nb[v][k++]=(((x+NX-1)%NX)*NY+y)*NZ+z;
    nb[v][k++]=(x*NY+((y+1)%NY))*NZ+z;
    nb[v][k++]=(x*NY+((y+NY-1)%NY))*NZ+z;
    nb[v][k++]=(x*NY+y)*NZ+((z+1)%NZ);
    nb[v][k++]=(x*NY+y)*NZ+((z+NZ-1)%NZ);
  }
}
/* greedy rollout from state; returns final length, fills rpath */
static int rollout(State*s,int jitter){
  memcpy(scnt,s->cnt,N); memcpy(sinp,s->inp,N);
  int len=s->len; memcpy(rpath,s->path,sizeof(int)*len);
  int v=s->end;
  while(1){
    int c[6],sc[6],m=0;
    for(int i=0;i<6;i++){int w=nb[v][i]; if(!sinp[w]&&scnt[w]==1)c[m++]=w;}
    if(!m)break;
    for(int j=0;j<m;j++){int w=c[j],t=0; for(int i=0;i<6;i++){int u=nb[w][i]; if(!sinp[u]&&scnt[u]<=1)t++;} sc[j]=t*8+(jitter? (int)(rnd()%8):0);}
    int bj=0; for(int j=1;j<m;j++) if(sc[j]<sc[bj]) bj=j;
    int w=c[bj];
    sinp[w]=1; for(int i=0;i<6;i++) scnt[nb[w][i]]++;
    rpath[len++]=w; v=w;
  }
  return len;
}
static int cmp(const void*a,const void*b){ const State*x=*(const State*const*)a; const State*y=*(const State*const*)b; return y->score - x->score; }

int main(int argc,char**argv){
  build();
  int K=argc>1?atoi(argv[1]):200;
  double tlim=argc>2?atof(argv[2]):10.0;
  int jitter=argc>3?atoi(argv[3]):0;
  unsigned seed=argc>4?(unsigned)atoi(argv[4]):1;
  rs^=((unsigned long long)seed*2654435761ULL)|1;
  t0=clock();
  int cap=K>N?K:N;
  State *cur=malloc(sizeof(State)*cap), *ch=malloc(sizeof(State)*cap*MAXC);
  State **list=malloc(sizeof(State*)*cap*MAXC);
  int ncur=0;
  for(int v=0;v<N;v++){
    State*s=&cur[ncur]; memset(s->cnt,0,N); memset(s->inp,0,N);
    s->inp[v]=1; for(int i=0;i<6;i++) s->cnt[nb[v][i]]++;
    s->end=v; s->len=1; s->path=malloc(sizeof(int)); s->path[0]=v; ncur++;
  }
  for(int lev=1;lev<N;lev++){
    if(((double)(clock()-t0))/CLOCKS_PER_SEC>tlim) break;
    int nn=0;
    for(int si=0;si<ncur;si++){
      State*s=&cur[si];
      int c[6],m=0;
      for(int i=0;i<6;i++){int w=nb[s->end][i]; if(!s->inp[w]&&s->cnt[w]==1)c[m++]=w;}
      for(int j=0;j<m;j++){
        int w=c[j]; if(nn>=cap*MAXC)break;
        State*d=&ch[nn];
        memcpy(d->cnt,s->cnt,N); memcpy(d->inp,s->inp,N);
        d->inp[w]=1; for(int i=0;i<6;i++) d->cnt[nb[w][i]]++;
        d->end=w; d->len=s->len+1;
        d->path=malloc(sizeof(int)*d->len); memcpy(d->path,s->path,sizeof(int)*s->len); d->path[s->len]=w;
        int rl=rollout(d,jitter);
        if(rl>bestlen){bestlen=rl;memcpy(bestpath,rpath,sizeof(int)*rl);savebest("/work/best.txt");}
        d->score=rl;
        list[nn]=d; nn++;
      }
    }
    if(!nn)break;
    qsort(list,nn,sizeof(State*),cmp);
    int keep=nn<K?nn:K;
    for(int i=0;i<ncur;i++) free(cur[i].path);
    for(int i=0;i<keep;i++) cur[i]=*list[i];
    for(int i=keep;i<nn;i++) free(list[i]->path);
    ncur=keep;
  }
  printf("beam2 K=%d jitter=%d best=%d\n",K,jitter,bestlen);
  savebest("/work/best.txt");
  return 0;
}
