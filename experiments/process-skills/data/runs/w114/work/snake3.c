#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 504
#define D0 7
#define D1 8
#define D2 9
#define MAXW 4000

static int A[N][6];
static double T0, TLIM;
static unsigned long long rs = 88172645463325252ULL;
static unsigned long long xr(void){ rs ^= rs<<13; rs ^= rs>>7; rs ^= rs<<17; return rs; }
static double now(void){ return (double)clock()/CLOCKS_PER_SEC; }

typedef struct {
  int len, cnt_free, score, parent, v;
} Child;

static int best[N], bestLen=0;
static void save(void){
  FILE *f=fopen("/work/solution.txt","w");
  for(int i=0;i<bestLen;i++){int v=best[i];fprintf(f,"%d %d %d\n",v/72,(v/9)%8,v%9);}
  fclose(f);
}

typedef struct {
  int len, cnt_free;
  int *path;
  int *blk;
  unsigned char *inp;
} Elem;

static Elem *bufA, *bufB;

static void alloc_elem(Elem*e){
  e->path=malloc(sizeof(int)*N);
  e->blk=malloc(sizeof(int)*N);
  e->inp=malloc(N);
}

int main(int argc,char**argv){
  TLIM=(argc>1)?atof(argv[1]):20.0;
  if(argc>2) rs=strtoull(argv[2],0,10)*2654435761ULL+12345ULL;
  int W=(argc>3)?atoi(argv[3]):300;
  int NOISE=(argc>4)?atoi(argv[4]):4;
  if(W>MAXW) W=MAXW;
  T0=now();
  int dims[3]={D0,D1,D2};
  for(int x=0;x<D0;x++)for(int y=0;y<D1;y++)for(int z=0;z<D2;z++){
    int v=x*72+y*9+z;int c[3]={x,y,z};int k=0;
    for(int d=0;d<3;d++){
      int p[3]={c[0],c[1],c[2]};
      p[d]=(p[d]+1)%dims[d];A[v][k++]=p[0]*72+p[1]*9+p[2];
      p[d]=c[d];p[d]=(p[d]+dims[d]-1)%dims[d];A[v][k++]=p[0]*72+p[1]*9+p[2];
    }
  }
  bufA=malloc(sizeof(Elem)*MAXW); bufB=malloc(sizeof(Elem)*MAXW);
  for(int i=0;i<MAXW;i++){alloc_elem(&bufA[i]);alloc_elem(&bufB[i]);}
  Child *ch=malloc(sizeof(Child)*MAXW*7);
  int nbeam=0;
  /* level 0: all starts */
  for(int s=0;s<N;s++){
    Elem*e=&bufA[nbeam];
    e->len=1; e->path[0]=s;
    memset(e->blk,0,sizeof(int)*N); memset(e->inp,0,N);
    e->inp[s]=1;
    int cf=N-1;
    for(int i=0;i<6;i++){int w=A[s][i]; if(!e->inp[w]){e->blk[w]++;cf--;}}
    e->cnt_free=cf;
    nbeam++;
  }
  int level=0;
  int restart=0;
  while(now()-T0<TLIM){
   restart++;
   level=0;
   nbeam=0;
  for(int s=0;s<N;s++){
    Elem*e=&bufA[nbeam];
    e->len=1; e->path[0]=s;
    memset(e->blk,0,sizeof(int)*N); memset(e->inp,0,N);
    e->inp[s]=1;
    int cf=N-1;
    for(int i=0;i<6;i++){int w=A[s][i]; if(!e->inp[w]){e->blk[w]++;cf--;}}
    e->cnt_free=cf;
    nbeam++;
  }
  while(nbeam>0 && now()-T0<TLIM){
    int nc=0;
    for(int i=0;i<nbeam;i++){
      Elem*e=&bufA[i];
      int v=e->path[e->len-1];
      for(int t=0;t<6;t++){
        int u=A[v][t];
        if(e->inp[u]||e->blk[u]!=1) continue;
        Child*c=&ch[nc++];
        c->parent=i; c->v=u; c->len=e->len+1;
        /* compute child cnt_free */
        int cf=e->cnt_free;
        /* u had blk==1 so not free; neighbors that were free become blocked */
        for(int j=0;j<6;j++){int w=A[u][j]; if(!e->inp[w]&&w!=u){ if(e->blk[w]==0) cf--; }}
        c->cnt_free=cf;
        c->score=(c->len+cf)*64 + (int)(xr()%(unsigned)(NOISE*64+1));
      }
    }
    if(nc==0) break;
    if(nc>W){
      /* quickselect: find W-th largest score */
      /* partial: use simple selection via nth_element-like */
      int lo=0, hi=nc-1, target=W-1;
      while(lo<hi){
        int pivot=ch[(lo+hi)/2].score;
        int i=lo,j=hi;
        while(i<=j){
          while(ch[i].score>pivot)i++;
          while(ch[j].score<pivot)j--;
          if(i<=j){Child tmp=ch[i];ch[i]=ch[j];ch[j]=tmp;i++;j--;}
        }
        if(target<=j) hi=j; else if(target>=i) lo=i; else break;
      }
    }
    int keep = nc<W? nc : W;
    /* materialize top keep into bufB (they are not sorted, just partitioned) */
    /* ensure we take the actual top keep: partition guarantees elements [0,keep-1] have score>= the rest */
    for(int i=0;i<keep;i++){
      Child*c=&ch[i];
      Elem*p=&bufA[c->parent];
      Elem*e=&bufB[i];
      e->len=c->len; e->cnt_free=c->cnt_free;
      memcpy(e->path,p->path,sizeof(int)*p->len);
      e->path[p->len]=c->v;
      memcpy(e->blk,p->blk,sizeof(int)*N);
      memcpy(e->inp,p->inp,N);
      int u=c->v;
      e->inp[u]=1;
      for(int j=0;j<6;j++){int w=A[u][j]; if(!e->inp[w]) e->blk[w]++;}
      if(e->len>bestLen){bestLen=e->len;memcpy(best,e->path,sizeof(int)*e->len);save();}
    }
    Elem*tmp=bufA;bufA=bufB;bufB=tmp;
    nbeam=keep;
    level++;
  }
  }
  fprintf(stderr,"restarts %d level %d best %d t=%.2f\n",restart,level,bestLen,now()-T0);
  save();
  printf("BEST %d\n",bestLen);
  return 0;
}
