#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 504
#define D0 7
#define D1 8
#define D2 9
#define MAXW 6000

static int A[N][6];
static double T0, TLIM;
static unsigned long long rs = 88172645463325252ULL;
static unsigned long long xr(void){ rs ^= rs<<13; rs ^= rs>>7; rs ^= rs<<17; return rs; }
static double now(void){ return (double)clock()/CLOCKS_PER_SEC; }

static int blk[N];
static unsigned char inp[N];
static int cpath[N];
static int clen, cfree;

static int best[N], bestLen=0;
static void save(void){
  FILE *f=fopen("/work/solution.txt","w");
  for(int i=0;i<bestLen;i++){int v=best[i];fprintf(f,"%d %d %d\n",v/72,(v/9)%8,v%9);}
  fclose(f);
}
static inline void addv(int v){
  if(blk[v]==0) cfree--;
  inp[v]=1;
  for(int i=0;i<6;i++){int w=A[v][i]; if(!inp[w]){ if(blk[w]==0) cfree--; blk[w]++; }}
}
static inline void undov(int v){
  inp[v]=0;
  for(int i=0;i<6;i++){int w=A[v][i]; if(!inp[w]){ blk[w]--; if(blk[w]==0) cfree++; }}
  if(blk[v]==0) cfree++;
}

static int rollout(int cap){
  int start=clen;
  while(clen-start<cap){
    int v=cpath[clen-1], bu=-1, bs=1000000;
    for(int i=0;i<6;i++){
      int u=A[v][i];
      if(inp[u]||blk[u]!=1) continue;
      int s=0;
      for(int j=0;j<6;j++){int w=A[u][j]; if(!inp[w]&&blk[w]==0) s++;}
      s = s*8 + (int)(xr()&7);
      if(s<bs){bs=s;bu=u;}
    }
    if(bu<0) break;
    cpath[clen++]=bu; addv(bu);
  }
  int L=clen;
  while(clen>start){ clen--; undov(cpath[clen]); }
  return L;
}

typedef struct { int len, cfree, score, parent, v; } Child;
static Child *CH; static int *IDX;
static int cmp_idx(const void*a,const void*b){int i=*(const int*)a,j=*(const int*)b; if(CH[i].score>CH[j].score)return -1; if(CH[i].score<CH[j].score)return 1; return 0;}
static void qsort_idx(int*idx,int n){ qsort(idx,n,sizeof(int),cmp_idx); }
typedef struct { int len, cfree; int *path, *blk; unsigned char *inp; } Elem;
static Elem *bufA,*bufB;

int main(int argc,char**argv){
  TLIM=(argc>1)?atof(argv[1]):20.0;
  if(argc>2) rs=strtoull(argv[2],0,10)*2654435761ULL+12345ULL;
  int W=(argc>3)?atoi(argv[3]):300;
  int NOISE=(argc>4)?atoi(argv[4]):4;
  int CAP=(argc>5)?atoi(argv[5]):0;
  int MAXPP=(argc>6)?atoi(argv[6]):3;
  if(W>MAXW)W=MAXW;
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
  bufA=malloc(sizeof(Elem)*MAXW);bufB=malloc(sizeof(Elem)*MAXW);
  for(int i=0;i<MAXW;i++){
    bufA[i].path=malloc(sizeof(int)*N);bufA[i].blk=malloc(sizeof(int)*N);bufA[i].inp=malloc(N);
    bufB[i].path=malloc(sizeof(int)*N);bufB[i].blk=malloc(sizeof(int)*N);bufB[i].inp=malloc(N);
  }
  Child *ch=malloc(sizeof(Child)*MAXW*7); CH=ch; IDX=malloc(sizeof(int)*MAXW*7);
  int *idx=IDX; int *sel=malloc(sizeof(int)*MAXW*7);
  int nbeam=0, level=0, restart=0;
  while(now()-T0<TLIM){
    restart++; level=0; nbeam=0;
    if(bestLen>20 && (xr()&1)){
      int lo=bestLen-70; if(lo<1)lo=1;
      for(int k=lo;k<=bestLen;k++){
        Elem*e=&bufA[nbeam];
        e->len=k; memcpy(e->path,best,sizeof(int)*k);
        memset(e->blk,0,sizeof(int)*N); memset(e->inp,0,N);
        int cf=N;
        for(int i=0;i<k;i++){int v=e->path[i];
          if(e->blk[v]==0)cf--;
          e->inp[v]=1;
          for(int j=0;j<6;j++){int w=A[v][j]; if(!e->inp[w]){ if(e->blk[w]==0)cf--; e->blk[w]++; }}
        }
        e->cfree=cf; nbeam++;
      }
    } else
    for(int s=0;s<N;s++){
      Elem*e=&bufA[nbeam];
      e->len=1;e->path[0]=s;
      memset(e->blk,0,sizeof(int)*N);memset(e->inp,0,N);
      e->inp[s]=1;int cf=N-1;
      for(int i=0;i<6;i++){int w=A[s][i];if(!e->inp[w]){e->blk[w]++;cf--;}}
      e->cfree=cf;nbeam++;
    }
    while(nbeam>0){
      if(now()-T0>TLIM) break;
      int nc=0;
      for(int i=0;i<nbeam;i++){
        Elem*e=&bufA[i];
        /* load state */
        memcpy(blk,e->blk,sizeof(int)*N); memcpy(inp,e->inp,N);
        memcpy(cpath,e->path,sizeof(int)*e->len); clen=e->len; cfree=e->cfree;
        int v=e->path[e->len-1];
        for(int t=0;t<6;t++){
          int u=A[v][t];
          if(inp[u]||blk[u]!=1) continue;
          addv(u); cpath[clen++]=u;
          int val;
          if(CAP>0){ val=rollout(CAP); }
          else { val=clen+cfree; }
          clen--; undov(u);
          Child*c=&ch[nc++];
          c->parent=i;c->v=u;c->len=e->len+1;
          c->score=val*64+(int)(xr()%(unsigned)(NOISE*64+1));
        }
      }
      if(nc==0) break;
      /* sort indices by score desc */
      for(int i=0;i<nc;i++) idx[i]=i;
      qsort_idx(idx,nc);
      int keep=0, total=0;
      int pcnt[MAXW];
      for(int i=0;i<W;i++) pcnt[i]=0;
      for(int pass=0;pass<3;pass++){
        int cap = (pass==0)? MAXPP : (pass==1? 4 : 1000);
        for(int i=0;i<nc && keep<W;i++){
          Child*c=&ch[idx[i]];
          if(pcnt[c->parent]>=cap) continue;
          if(pass>0 && c->parent<0) continue;
          pcnt[c->parent]++;
          sel[keep++]=idx[i];
        }
        if(keep>=W) break;
      }
      for(int i=0;i<keep;i++){
        Child*c=&ch[sel[i]];
        Elem*p=&bufA[c->parent];
        Elem*e=&bufB[i];
        e->len=c->len;e->cfree=p->cfree;
        memcpy(e->path,p->path,sizeof(int)*p->len);
        e->path[p->len]=c->v;
        memcpy(e->blk,p->blk,sizeof(int)*N);memcpy(e->inp,p->inp,N);
        int u=c->v;e->inp[u]=1;
        for(int j=0;j<6;j++){int w=A[u][j];if(!e->inp[w])e->blk[w]++;}
        int cf=p->cfree;
        for(int j=0;j<6;j++){int w=A[u][j];if(!p->inp[w]&&p->blk[w]==0)cf--;}
        e->cfree=cf;
        if(e->len>bestLen){bestLen=e->len;memcpy(best,e->path,sizeof(int)*e->len);save();}
      }
      Elem*t=bufA;bufA=bufB;bufB=t;
      nbeam=keep;level++;
    }
  }
  fprintf(stderr,"restarts %d level %d best %d t=%.2f\n",restart,level,bestLen,now()-T0);
  save();
  printf("BEST %d\n",bestLen);
  return 0;
}
