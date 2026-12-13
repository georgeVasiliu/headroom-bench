#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)

static int nbr[N][6];
static int best=0, bestpath[N];
static unsigned int rngstate=881726454u;
static inline unsigned int rnd(void){ rngstate^=rngstate<<13; rngstate^=rngstate>>17; rngstate^=rngstate<<5; return rngstate;}

typedef struct {
  short plen;
  int score;
  unsigned char inpath[N];
  unsigned char cnt[N];
  int path[N];
} State;

static void build(void){
  int d[3]={NX,NY,NZ};
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=(x*NY+y)*NZ+z, k=0;
    int c[3]={x,y,z};
    for(int a=0;a<3;a++){
      int c2[3]; memcpy(c2,c,sizeof c);
      c2[a]=(c[a]+1)%d[a]; nbr[v][k++]=(c2[0]*NY+c2[1])*NZ+c2[2];
      memcpy(c2,c,sizeof c);
      c2[a]=(c[a]+d[a]-1)%d[a]; nbr[v][k++]=(c2[0]*NY+c2[1])*NZ+c2[2];
    }
  }
}

static void savebest(void){
  FILE*f=fopen("best.txt","w");
  for(int i=0;i<best;i++){int v=bestpath[i];fprintf(f,"%d %d %d\n",v/(NY*NZ),(v/NZ)%NY,v%NZ);}
  fclose(f);
}

static void record(const State*s){
  if(s->plen>best){ best=s->plen; memcpy(bestpath,s->path,sizeof(int)*best); savebest(); }
}

static inline int usable(const State*s){
  int c=0; for(int i=0;i<N;i++) if(!s->inpath[i]&&s->cnt[i]<=1) c++; return c;
}

static State *kids; static int *idx;
static int K=2000;

static int cmpdesc(const void*A,const void*B){
  int a=*(const int*)A,b=*(const int*)B;
  int sa=kids[a].score, sb=kids[b].score;
  if(sa!=sb) return sb-sa;
  return (a<b)?-1:1;
}

int main(int argc,char**argv){
  double secs = argc>1? atof(argv[1]) : 5.0;
  K = argc>2? atoi(argv[2]) : 2000;
  int hmode = argc>3? atoi(argv[3]) : 0;
  unsigned int seed = argc>4? (unsigned)atoi(argv[4]) : 1;
  rngstate = seed*2654435761u + 12345u;
  build();
  int MAXKIDS=K*6+10;
  kids = malloc((size_t)MAXKIDS*sizeof(State));
  idx = malloc((size_t)MAXKIDS*sizeof(int));
  State *cur = malloc((size_t)K*sizeof(State));
  clock_t t0=clock();
  long long runs=0;
  while(1){
    if(((double)(clock()-t0)/CLOCKS_PER_SEC)>secs) break;
    /* init beam with random starts */
    for(int i=0;i<K;i++){
      State*s=&cur[i]; memset(s,0,sizeof(State));
      int v=rnd()%N; s->path[0]=v; s->plen=1; s->inpath[v]=1;
      for(int k=0;k<6;k++) s->cnt[nbr[v][k]]++;
      s->score=0;
    }
    int nc=K;
    while(nc>0){
      int nk=0;
      for(int i=0;i<nc;i++){
        State*s=&cur[i];
        int v=s->path[s->plen-1];
        int cand[6],cc=0;
        for(int k=0;k<6;k++){int u=nbr[v][k]; if(!s->inpath[u]&&s->cnt[u]==1) cand[cc++]=u;}
        if(cc==0){ record(s); continue; }
        for(int j=0;j<cc;j++){
          State*d=&kids[nk]; memcpy(d,s,sizeof(State));
          int u=cand[j];
          d->path[d->plen++]=u; d->inpath[u]=1;
          int nu=0;
          for(int k=0;k<6;k++){int w=nbr[u][k]; if(!d->inpath[w]&&d->cnt[w]==1) nu++; d->cnt[w]++; }
          int sc;
          if(hmode==0) sc = nu*1000 + (int)(rnd()%1000);
          else if(hmode==1) sc = nu*1000 - (int)(rnd()%1000);
          else if(hmode==2) sc = (int)(rnd()%100000);
          else sc = nu;
          d->score=sc;
          idx[nk]=nk; nk++;
        }
      }
      if(nk==0) break;
      if(nk>K){
        qsort(idx,nk,sizeof(int),cmpdesc);
        for(int i=0;i<K;i++){ State tmp; memcpy(&tmp,&kids[idx[i]],sizeof(State)); memcpy(&cur[i],&tmp,sizeof(State)); }
        nc=K;
      } else {
        for(int i=0;i<nk;i++){ State tmp; memcpy(&tmp,&kids[idx[i]],sizeof(State)); memcpy(&cur[i],&tmp,sizeof(State)); }
        nc=nk;
      }
      if(cur[0].plen>best) record(&cur[0]);
    }
    runs++;
  }
  fprintf(stderr,"best=%d runs=%lld K=%d\n",best,runs,K);
  return 0;
}
