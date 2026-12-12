#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define NV (NX*NY*NZ)

static int nb[NV][6];
static int16_t bestpath[NV]; static int blen=0;
static double tstart,TLIM;
static unsigned long long rs=12345;
static inline unsigned long long xr(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rnd(int n){return (int)(xr()%(unsigned)n);}
static double now(void){struct timespec ts;clock_gettime(CLOCK_MONOTONIC,&ts);return ts.tv_sec+1e-9*ts.tv_nsec;}

static void build(void){
  int x,y,z;
  for(x=0;x<NX;x++)for(y=0;y<NY;y++)for(z=0;z<NZ;z++){
    int v=(x*NY+y)*NZ+z,t=0;
    nb[v][t++]=(((x+1)%NX)*NY+y)*NZ+z;
    nb[v][t++]=(((x+NX-1)%NX)*NY+y)*NZ+z;
    nb[v][t++]=(x*NY+(y+1)%NY)*NZ+z;
    nb[v][t++]=(x*NY+(y+NY-1)%NY)*NZ+z;
    nb[v][t++]=(x*NY+y)*NZ+(z+1)%NZ;
    nb[v][t++]=(x*NY+y)*NZ+(z+NZ-1)%NZ;
  }
}

static void savebest(void){
  FILE*f=fopen("/work/best.txt","w");
  if(!f)return;
  for(int i=0;i<blen;i++){int v=bestpath[i];int z=v%NZ,y=(v/NZ)%NY,x=v/(NZ*NY);fprintf(f,"%d %d %d\n",x,y,z);}
  fclose(f);
}

typedef struct { int16_t path[NV]; uint8_t blk[NV]; int16_t plen; } St;

static St *cur,*nxt,*sel;
static int ncur;
static int B;
static int *cscore; static int *cidx; static int *bcnt; static int MAXSC;

static void initState(St*s,const int16_t*prefix,int n){
  memset(s->blk,0,NV);
  memcpy(s->path,prefix,n*sizeof(int16_t));
  s->plen=n;
  for(int i=0;i<n;i++){int w=prefix[i];for(int k=0;k<6;k++)s->blk[nb[w][k]]++;s->blk[w]++;}
}

int main(int argc,char**argv){
  build();
  TLIM=atof(argv[1]); B=atoi(argv[2]); int alpha=atoi(argv[3]);
  rs^=(unsigned long long)(argc>4?atoi(argv[4]):1)*0x9E3779B97F4A7C15ULL;
  for(int i=0;i<30;i++)xr();
  cur=malloc(sizeof(St)*(size_t)B);
  nxt=malloc(sizeof(St)*(size_t)6*B);
  sel=malloc(sizeof(St)*(size_t)B);
  cscore=malloc(sizeof(int)*(size_t)6*B);
  cidx=malloc(sizeof(int)*(size_t)6*B);
  MAXSC=504*8+6*alpha+8;
  bcnt=malloc(sizeof(int)*(size_t)(MAXSC+2));
  tstart=now();
  int16_t tmp[NV];
  long long rounds=0;
  while(now()-tstart<TLIM){
    rounds++;
    ncur=B;
    for(int i=0;i<B;i++){
      St*s=&cur[i];
      int mode=rnd(4);
      if(blen>20&&mode>0){
        int cut;
        if(mode==1) cut=blen-rnd(blen/4+2);
        else if(mode==2) cut=blen-rnd(blen/2+2);
        else cut=1+rnd(blen);
        if(cut<1)cut=1;
        initState(s,bestpath,cut);
      } else {
        int v=rnd(NV); tmp[0]=v; initState(s,tmp,1);
      }
    }
    while(ncur>0&&now()-tstart<TLIM){
      int nc_all=0;
      for(int i=0;i<ncur;i++){
        St*s=&cur[i];
        int h=s->path[s->plen-1];
        if(s->plen>blen){blen=s->plen;memcpy(bestpath,s->path,blen*2);savebest();}
        int cand[6],ncc=0;
        for(int k=0;k<6;k++){int w=nb[h][k]; if(s->blk[w]==1)cand[ncc++]=w;}
        for(int j=0;j<ncc;j++){
          int w=cand[j];
          St*c=&nxt[nc_all];
          memcpy(c->path,s->path,s->plen*2);
          memcpy(c->blk,s->blk,NV);
          c->path[s->plen]=(int16_t)w; c->plen=s->plen+1;
          for(int k=0;k<6;k++)c->blk[nb[w][k]]++;
          c->blk[w]++;
          int ext=0; for(int k=0;k<6;k++) if(c->blk[nb[w][k]]==0) ext++;
          cscore[nc_all]=c->plen*8+ext*alpha+(int)(xr()&1);
          nc_all++;
        }
      }
      if(nc_all==0)break;
      /* counting sort descending by score */
      memset(bcnt,0,sizeof(int)*(MAXSC+2));
      for(int i=0;i<nc_all;i++)bcnt[cscore[i]]++;
      int acc=0;
      for(int s=MAXSC+1;s>=0;s--){int c=bcnt[s];bcnt[s]=acc;acc+=c;}
      for(int i=0;i<nc_all;i++)cidx[bcnt[cscore[i]]++]=i;
      int take=nc_all<B?nc_all:B;
      for(int i=0;i<take;i++)memcpy(&sel[i],&nxt[cidx[i]],sizeof(St));
      St*t=cur;cur=sel;sel=t;
      ncur=take;
    }
  }
  fprintf(stderr,"best=%d rounds=%lld\n",blen,rounds);
  savebest();
  return 0;
}
