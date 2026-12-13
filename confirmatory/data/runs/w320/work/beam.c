#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#define XD 7
#define YD 8
#define ZD 9
#define N (XD*YD*ZD)
static int nbr[N][6];
static uint64_t rs=88172645463325252ULL;
static inline uint64_t rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int vid(int x,int y,int z){return (x*YD+y)*ZD+z;}
static void build(){
  for(int x=0;x<XD;x++)for(int y=0;y<YD;y++)for(int z=0;z<ZD;z++){
    int v=vid(x,y,z),k=0;
    nbr[v][k++]=vid((x+1)%XD,y,z); nbr[v][k++]=vid((x+XD-1)%XD,y,z);
    nbr[v][k++]=vid(x,(y+1)%YD,z); nbr[v][k++]=vid(x,(y+YD-1)%YD,z);
    nbr[v][k++]=vid(x,y,(z+1)%ZD); nbr[v][k++]=vid(x,y,(z+ZD-1)%ZD);
  }
}
#define WORDS ((N+63)/64)
#define MAXLEV 520
typedef struct { int end,par; short cnt[N]; uint64_t used[WORDS]; } St;
static St *cur,*nxt;
static int *cpar,*cv,*csc;
static int B;
static int bestlen=0; static int bestpath[N];
static int *hpar[MAXLEV],*hv[MAXLEV];
static int cmpv;
static int cmpf(const void*A,const void*Bp){int a=*(int*)A,b=*(int*)Bp;return csc[b]-csc[a];}
static void run(){
  for(int l=0;l<MAXLEV;l++){memset(hpar[l],0,sizeof(int)*B);memset(hv[l],0,sizeof(int)*B);}
  for(int i=0;i<N;i++){St*s=&cur[i];s->end=i;s->par=-1;memset(s->cnt,0,sizeof(short)*N);memset(s->used,0,sizeof(uint64_t)*WORDS);
    s->used[i>>6]|=1ULL<<(i&63);for(int j=0;j<6;j++)s->cnt[nbr[i][j]]++;}
  int nb=N,len=1;
  int lev=0;
  while(lev<MAXLEV-2){
    int nchild=0;
    for(int s=0;s<nb;s++){
      St*st=&cur[s];int v=st->end;
      for(int j=0;j<6;j++){
        int w=nbr[v][j];
        if((st->used[w>>6]>>(w&63))&1)continue;
        if(st->cnt[w]>1)continue;
        int sc=0;
        for(int k=0;k<6;k++){int u=nbr[w][k]; if(!((st->used[u>>6]>>(u&63))&1)&&st->cnt[u]==0)sc++;}
        cpar[nchild]=s;cv[nchild]=w;csc[nchild]=sc*256+(int)(rnd()&255);nchild++;
      }
    }
    if(!nchild)break;
    int take=nchild<B?nchild:B;
    static int *idx=0; if(!idx)idx=malloc(sizeof(int)*B*6);
    for(int i=0;i<nchild;i++)idx[i]=i;
    if(nchild>1)qsort(idx,nchild,sizeof(int),cmpf);
    for(int t=0;t<take;t++){
      int c=idx[t];int p=cpar[c];int w=cv[c];
      St*a=&cur[p],*b=&nxt[t];
      b->end=w;b->par=p;
      memcpy(b->cnt,a->cnt,sizeof(short)*N);
      memcpy(b->used,a->used,sizeof(uint64_t)*WORDS);
      b->used[w>>6]|=1ULL<<(w&63);
      for(int j=0;j<6;j++)b->cnt[nbr[w][j]]++;
      hpar[lev][t]=p;hv[lev][t]=w;
    }
    lev++;len++;
    St*tmp=cur;cur=nxt;nxt=tmp;nb=take;
    if(len>bestlen){bestlen=len;
      int s=0;
      bestpath[len-1]=cur[s].end;
      for(int l=lev-1;l>=0;l--){bestpath[l]=hv[l][s];s=hpar[l][s];}
    }
  }
}
int main(int argc,char**argv){
  B=atoi(argv[1]); double tl=atof(argv[2]);
  build();
  cur=malloc(sizeof(St)*B);nxt=malloc(sizeof(St)*B);
  cpar=malloc(sizeof(int)*B*6);cv=malloc(sizeof(int)*B*6);csc=malloc(sizeof(int)*B*6);
  for(int l=0;l<MAXLEV;l++){hpar[l]=malloc(sizeof(int)*B);hv[l]=malloc(sizeof(int)*B);}
  clock_t t0=clock();int runs=0;
  while(1){
    run();runs++;
    if((double)(clock()-t0)/CLOCKS_PER_SEC>tl)break;
  }
  printf("runs %d best %d\n",runs,bestlen);
  FILE*f=fopen("best_beam.txt","w");
  for(int i=0;i<bestlen;i++){int v=bestpath[i];fprintf(f,"%d %d %d\n",v/(YD*ZD),(v/ZD)%YD,v%ZD);}
  fclose(f);
  return 0;
}
