#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

#define NX 7
#define NY 8
#define NZ 9
#define N 504
#define MAXW 40000

int nbr[N][6];

typedef struct { unsigned char cnt[N]; uint64_t inS[8]; int last; int addable; int node; int score; } St;

St *cur, *nxt, *cand;

/* pool for reconstruction */
typedef struct { int parent; int v; } PNode;
PNode *pool; long long poolCap, poolCnt;

static uint64_t rs=12345;
static inline uint64_t rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd()%(uint64_t)n); }

static inline int getS(St*s,int v){ return (s->inS[v>>6]>>(v&63))&1ULL; }
static inline void setS(St*s,int v){ s->inS[v>>6]|=1ULL<<(v&63); }

void buildNbr(){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int i=(x*NY+y)*NZ+z; int k=0; int d[3]={NX,NY,NZ};
    for(int a=0;a<3;a++)for(int s=-1;s<=1;s+=2){
      int t[3]={x,y,z}; t[a]=(t[a]+s+d[a])%d[a];
      nbr[i][k++]=(t[0]*NY+t[1])*NZ+t[2];
    }
  }
}

/* hash table for dedupe */
#define HBITS 20
#define HSIZE (1<<HBITS)
int *htab; 

static inline uint64_t hashSt(St*s){
  uint64_t h=1469598103934665603ULL;
  for(int i=0;i<8;i++){ h^=s->inS[i]; h*=1099511628211ULL; }
  h^=s->last; h*=1099511628211ULL;
  return h;
}

int cmpDesc(const void*a,const void*b){
  const St*x=a,*y=b;
  if(x->score!=y->score) return y->score-x->score;
  return 0;
}

int bestLen=0, bestNode=-1;
int bestPath[N];

void reconstruct(int node){
  int tmp[N]; int k=0;
  while(node>=0){ tmp[k++]=pool[node].v; node=pool[node].parent; }
  bestLen=k;
  for(int i=0;i<k;i++) bestPath[i]=tmp[k-1-i];
}

int main(int argc,char**argv){
  int W = argc>1?atoi(argv[1]):2000;
  int noise = argc>2?atoi(argv[2]):0;
  if(argc>3) rs=strtoull(argv[3],0,10)*2654435761ULL+7;
  const char*outf=argc>4?argv[4]:"beam.txt";
  if(W>MAXW) W=MAXW;
  buildNbr();
  cur=malloc(sizeof(St)*(size_t)W+16);
  nxt=malloc(sizeof(St)*(size_t)W+16);
  cand=malloc(sizeof(St)*(size_t)(6*(W>N?W:N)+256));
  poolCap = 8LL*W*400; pool=malloc(sizeof(PNode)*poolCap);
  htab=malloc(sizeof(int)*HSIZE);
  poolCnt=0;
  /* level 0: all vertices */
  int nc=0;
  for(int v=0;v<N;v++){
    St*s=&cand[nc];
    memset(s->cnt,0,N); memset(s->inS,0,64);
    s->inS[v>>6]|=1ULL<<(v&63); s->last=v; s->addable=N-1;
    for(int k=0;k<6;k++) s->cnt[nbr[v][k]]++;
    /* addable: vertices not in S with cnt<=1: all except v itself (cnt[v] may be 1 due to cycle? no, nbr of v are distinct from v) */
    s->addable = N-1 - 0;
    /* recompute properly */
    int a=0; for(int w=0;w<N;w++){ if(!( (s->inS[w>>6]>>(w&63))&1ULL) && s->cnt[w]<=1) a++; }
    s->addable=a;
    s->node=poolCnt; pool[poolCnt].parent=-1; pool[poolCnt].v=v; poolCnt++;
    s->score=a; nc++;
  }
  int depth=1;
  int curN=nc;
  memcpy(cur,cand,sizeof(St)*(size_t)nc);
  while(curN>0 && depth<N){
    /* expand */
    int cc=0;
    for(int i=0;i<curN;i++){
      St*s=&cur[i];
      int u=s->last;
      for(int k=0;k<6;k++){
        int v=nbr[u][k];
        if(getS(s,v)) continue;
        if(s->cnt[v]!=1) continue;
        if(cc>=6*(W>N?W:N)+200) break;
        St*t=&cand[cc];
        memcpy(t->cnt,s->cnt,N);
        memcpy(t->inS,s->inS,64);
        t->last=v; setS(t,v);
        int a=s->addable-1;
        for(int m=0;m<6;m++){ int w=nbr[v][m]; if(!getS(t,w)){ if(++t->cnt[w]==2) a--; } }
        t->addable=a;
        t->node=poolCnt; pool[poolCnt].parent=s->node; pool[poolCnt].v=v; poolCnt++;
        t->score = a + (noise? rndi(noise+1):0);
        cc++;
      }
    }
    if(cc==0) break;
    /* dedupe: sort by score desc then keep top W with unique (inS,last) */
    qsort(cand,cc,sizeof(St),cmpDesc);
    for(int i=0;i<HSIZE;i++) htab[i]=-1;
    int keep=0;
    for(int i=0;i<cc && keep<W;i++){
      uint64_t h=hashSt(&cand[i]);
      int slot=(int)(h&(HSIZE-1));
      int dup=0;
      while(htab[slot]>=0){
        St*o=&nxt[htab[slot]];
        if(o->last==cand[i].last && memcmp(o->inS,cand[i].inS,64)==0){ dup=1; break; }
        slot=(slot+1)&(HSIZE-1);
      }
      if(dup) continue;
      nxt[keep]=cand[i];
      htab[slot]=keep;
      keep++;
    }
    /* best so far */
    for(int i=0;i<keep;i++) if(depth+1>bestLen && i==0){
      /* depth+1 vertices in path */
      bestLen=depth+1; reconstruct(nxt[0].node);
    }
    St*tmpS=cur; cur=nxt; nxt=tmpS; curN=keep; depth++;
  }
  printf("W=%d noise=%d best=%d\n",W,noise,bestLen);
  FILE*f=fopen(outf,"w");
  for(int i=0;i<bestLen;i++){ int v=bestPath[i];
    int x=v/(NY*NZ), r=v%(NY*NZ), y=r/NZ, z=r%NZ;
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
  return 0;
}
