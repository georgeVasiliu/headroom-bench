#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define N 504
#define WMAX 4000
typedef struct { uint64_t in[8]; uint16_t e0,e1; uint8_t cnt[N]; } St;

static int adjv[N][6];
static St *cur, *nxt;
static int *hp; static int *hps; static int hn;
static int (*hist_parent)[WMAX]; static int (*hist_u)[WMAX]; static signed char (*hist_side)[WMAX];
static uint64_t rs=12345;
static inline uint64_t xr(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rnd(int n){return (int)(xr()%(uint64_t)n);}
static inline int id3(int x,int y,int z){return (x*8+y)*9+z;}
static inline int inS(const St*s,int u){return (int)((s->in[u>>6]>>(u&63))&1);}
static inline void s_add(St*s,int u){for(int k=0;k<6;k++)s->cnt[adjv[u][k]]++;s->in[u>>6]|=1ULL<<(u&63);}
static inline void s_del(St*s,int u){for(int k=0;k<6;k++)s->cnt[adjv[u][k]]--;s->in[u>>6]&=~(1ULL<<(u&63));}

static void build(void){
  for(int x=0;x<7;x++)for(int y=0;y<8;y++)for(int z=0;z<9;z++){
    int u=id3(x,y,z);int c=0;
    adjv[u][c++]=id3((x+1)%7,y,z); adjv[u][c++]=id3((x+6)%7,y,z);
    adjv[u][c++]=id3(x,(y+1)%8,z); adjv[u][c++]=id3(x,(y+7)%8,z);
    adjv[u][c++]=id3(x,y,(z+1)%9); adjv[u][c++]=id3(x,y,(z+8)%9);
  }
}

static int addbuf[256];
/* randomized Warnsdorff rollout; returns #added, undoes everything */
static int rollout(St*s,int R,int noise){
  int na=0;
  uint16_t e0=s->e0,e1=s->e1;
  while(na<R){
    int bu[12],bs[12],nb=0;
    for(int k=0;k<6;k++){int u=adjv[e0][k]; if(!inS(s,u)&&s->cnt[u]==1){bu[nb]=u;bs[nb]=0;nb++;}}
    if(e1!=e0) for(int k=0;k<6;k++){int u=adjv[e1][k]; if(!inS(s,u)&&s->cnt[u]==1){bu[nb]=u;bs[nb]=1;nb++;}}
    if(!nb) break;
    int pick=0;
    {int bw=1<<30,cm=0;
     for(int i=0;i<nb;i++){int u=bu[i];int c=0;
       for(int k=0;k<6;k++){int w=adjv[u][k];if(!inS(s,w)&&s->cnt[w]==0)c++;}
       if(c<bw){bw=c;pick=i;cm=1;}else if(c==bw){cm++;if(rnd(cm)==0)pick=i;}}
    }
    int u=bu[pick];
    s_add(s,u); addbuf[na++]=u;
    if(bs[pick]) e1=(uint16_t)u; else e0=(uint16_t)u;
  }
  for(int i=na-1;i>=0;i--) s_del(s,addbuf[i]);
  (void)noise;
  return na;
}

static inline int freeopts(const St*s,uint16_t e0,uint16_t e1){
  int c=0;
  for(int k=0;k<6;k++){int u=adjv[e0][k]; if(!inS(s,u)&&s->cnt[u]==1)c++;}
  if(e1!=e0) for(int k=0;k<6;k++){int u=adjv[e1][k]; if(!inS(s,u)&&s->cnt[u]==1)c++;}
  return c;
}

static void hpush(int idx,int sc,int W){
  if(hn<W){int i=hn++;hp[i]=idx;hps[i]=sc;
    while(i>0){int p=(i-1)/2; if(hps[p]<=hps[i])break; int t=hp[p];hp[p]=hp[i];hp[i]=t; t=hps[p];hps[p]=hps[i];hps[i]=t; i=p;}
  } else if(sc>hps[0]){hp[0]=idx;hps[0]=sc;int i=0;
    for(;;){int l=2*i+1,r=l+1,s2=i;
      if(l<hn&&hps[l]<hps[s2])s2=l; if(r<hn&&hps[r]<hps[s2])s2=r;
      if(s2==i)break; int t=hp[s2];hp[s2]=hp[i];hp[i]=t; t=hps[s2];hps[s2]=hps[i];hps[i]=t; i=s2;}
  }
}

int main(int argc,char**argv){
  int W=atoi(argv[1]), R=atoi(argv[2]);
  rs=strtoull(argv[3],0,10)*6364136223846793005ULL+1442695040888963407ULL;
  if(!rs)rs=88172645463325252ULL;
  double TL=atof(argv[4]);
  const char*fn=argv[5];
  build();
  cur=malloc(sizeof(St)*W); nxt=malloc(sizeof(St)*W);
  hp=malloc(sizeof(int)*W); hps=malloc(sizeof(int)*W);
  hist_parent=malloc(sizeof(int)*WMAX*N); hist_u=malloc(sizeof(int)*WMAX*N);
  hist_side=malloc(sizeof(signed char)*WMAX*N);
  if(!cur||!nxt||!hist_parent) {fprintf(stderr,"oom\n");return 1;}
  clock_t t0=clock();
  St sc;
  /* level 0 */
  memset(&cur[0],0,sizeof(St)); cur[0].e0=0xffff; cur[0].e1=0xffff;
  int Wcur=1, depth=0;
  /* children records */
  int maxc=W*12+N+16;
  int *cu=malloc(sizeof(int)*maxc), *cside=malloc(sizeof(int)*maxc), *cpar=malloc(sizeof(int)*maxc), *csc=malloc(sizeof(int)*maxc);
  for(int d=1; d<=N; d++){
    if((double)(clock()-t0)/CLOCKS_PER_SEC>TL){fprintf(stderr,"timeout at depth %d\n",d-1);break;}
    int nc=0; hn=0;
    for(int i=0;i<Wcur;i++){
      St*P=&cur[i];
      if(P->e0==0xffff){
        for(int u=0;u<N;u++){
          memcpy(&sc,P,sizeof(St)); s_add(&sc,u); sc.e0=sc.e1=(uint16_t)u;
          int l=rollout(&sc,R,0); int f=freeopts(&sc,sc.e0,sc.e1);
          cu[nc]=u;cside[nc]=2;cpar[nc]=i;csc[nc]=l*64+(f>63?63:f);
          hpush(nc,csc[nc],W); nc++;
        }
        continue;
      }
      for(int side=0;side<2;side++){
        int e = side? P->e1 : P->e0;
        for(int k=0;k<6;k++){ int u=adjv[e][k];
          if(inS(P,u)||P->cnt[u]!=1) continue;
          memcpy(&sc,P,sizeof(St)); s_add(&sc,u);
          if(side) sc.e1=(uint16_t)u; else sc.e0=(uint16_t)u;
          int l=rollout(&sc,R,0); int f=freeopts(&sc,sc.e0,sc.e1);
          cu[nc]=u;cside[nc]=side;cpar[nc]=i;csc[nc]=l*64+(f>63?63:f);
          hpush(nc,csc[nc],W); nc++;
        }
      }
    }
    if(hn==0) break;
    /* materialize top W in heap order */
    for(int j=0;j<hn;j++){
      int c=hp[j];
      St*P=&cur[cpar[c]];
      memcpy(&nxt[j],P,sizeof(St));
      s_add(&nxt[j],cu[c]);
      if(cside[c]==0) nxt[j].e0=(uint16_t)cu[c]; else if(cside[c]==1) nxt[j].e1=(uint16_t)cu[c]; else {nxt[j].e0=nxt[j].e1=(uint16_t)cu[c];}
      hist_parent[d][j]=cpar[c]; hist_u[d][j]=cu[c]; hist_side[d][j]=(signed char)cside[c];
    }
    /* swap */
    St*tmp=cur;cur=nxt;nxt=tmp; Wcur=hn; depth=d;
    /* dedupe not done */
  }
  fprintf(stderr,"depth=%d\n",depth);
  if(depth>0){
    static int chain[N+1]; int idx=0;
    for(int d=depth;d>=1;d--){ chain[d]=idx; idx=hist_parent[d][idx]; }
    static int path[2*N]; int lo=N,hi=N;
    path[hi++]=hist_u[1][chain[1]];
    for(int d=2;d<=depth;d++){
      int u=hist_u[d][chain[d]]; int side=hist_side[d][chain[d]];
      if(side) path[hi++]=u; else path[--lo]=u;
    }
    FILE*f=fopen(fn,"w");
    for(int i=lo;i<hi;i++){int u=path[i];int z=u%9,y=(u/9)%8,x=u/72;fprintf(f,"%d %d %d\n",x,y,z);}
    fclose(f);
  }
  return 0;
}
