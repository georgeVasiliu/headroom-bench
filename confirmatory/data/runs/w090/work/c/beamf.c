#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)
#define WMAX 6000
#define SMAX 9000
static int nbr[N][6];
static inline int vid(int x,int y,int z){return (x*NY+y)*NZ+z;}
static unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long xr(){rngstate^=rngstate<<13;rngstate^=rngstate>>7;rngstate^=rngstate<<17;return rngstate;}
static inline int rnd(int n){return (int)(xr()%(unsigned long long)n);}

typedef struct {
  unsigned char cnt[N];
  unsigned char used[N];
  unsigned short path[N];
  short m;
} State;
static State *beam,*beam2;
static int best=0,bestpath[N];
static int tag=0;
static int q[N],stamp=0,markstamp[N];
static int cpar[WMAX*7],cver[WMAX*7],cscore[WMAX*7];
static int cnts[SMAX];

static void savebest(){
  char fn[80];sprintf(fn,"/work/c/tmp_%d.txt",tag);
  FILE*f=fopen(fn,"w");
  for(int i=0;i<best;i++){int v=bestpath[i];int z=v%NZ,y=(v/NZ)%NY,x=v/(NZ*NY);fprintf(f,"%d %d %d\n",x,y,z);}
  fclose(f);rename(fn,"/work/solution.txt");
}
static inline void addv(State*s,int u){s->used[u]=1;for(int i=0;i<6;i++)s->cnt[nbr[u][i]]++;}
static inline void remv(State*s,int u){s->used[u]=0;for(int i=0;i<6;i++)s->cnt[nbr[u][i]]--;}
static int reach(State*s,int u){
  stamp++;
  int head=0,tail=0,tot=0,leaves=0;
  for(int i=0;i<6;i++){
    int w=nbr[u][i];
    if(!s->used[w]&&s->cnt[w]==1){markstamp[w]=stamp;q[tail++]=w;tot++;}
  }
  while(head<tail){
    int v=q[head++];int dg=0;
    for(int i=0;i<6;i++){
      int w=nbr[v][i];
      if(!s->used[w]&&s->cnt[w]==0){dg++;if(markstamp[w]!=stamp){markstamp[w]=stamp;q[tail++]=w;tot++;}}
    }
    if(dg<=1)leaves++;
  }
  return tot-(leaves>0?leaves-1:0);
}

int main(int argc,char**argv){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=vid(x,y,z),k=0;
    nbr[v][k++]=vid((x+1)%NX,y,z);nbr[v][k++]=vid((x+NX-1)%NX,y,z);
    nbr[v][k++]=vid(x,(y+1)%NY,z);nbr[v][k++]=vid(x,(y+NY-1)%NY,z);
    nbr[v][k++]=vid(x,y,(z+1)%NZ);nbr[v][k++]=vid(x,y,(z+NZ-1)%NZ);
  }
  double tlimit=argc>1?atof(argv[1]):10.0;
  int W=argc>2?atoi(argv[2]):1000;
  tag=argc>3?atoi(argv[3]):0;
  if(argc>4)rngstate=(unsigned long long)atoll(argv[4])*2654435761ULL+12345;
  int noise=argc>5?atoi(argv[5]):0;
  int thr0=argc>6?atoi(argv[6]):0;
  best=thr0;
  if(W>WMAX)W=WMAX;
  beam=malloc(sizeof(State)*W);
  beam2=malloc(sizeof(State)*W);
  struct timespec t0,t1;clock_gettime(CLOCK_MONOTONIC,&t0);
  int runs=0;
  while(1){
    clock_gettime(CLOCK_MONOTONIC,&t1);
    double el=(t1.tv_sec-t0.tv_sec)+1e-9*(t1.tv_nsec-t0.tv_nsec);
    if(el>tlimit)break;
    runs++;
    int nb=1;
    State*s=&beam[0];
    memset(s->cnt,0,sizeof s->cnt);memset(s->used,0,sizeof s->used);
    int st=rnd(N);
    s->path[0]=st;s->m=1;addv(s,st);
    while(1){
      int nn=0;
      for(int i=0;i<nb;i++){
        State*s=&beam[i];
        int e=s->path[s->m-1];
        for(int j=0;j<6;j++){
          int w=nbr[e][j];
          if(!s->used[w]&&s->cnt[w]==1){
            addv(s,w);
            int r=reach(s,w);
            remv(s,w);
            int sc=r*16+(noise?rnd(noise):0);
            if(sc>=SMAX)sc=SMAX-1;
            if(nn<WMAX*7){cpar[nn]=i;cver[nn]=w;cscore[nn]=sc;nn++;}
          }
        }
      }
      if(nn==0)break;
      int keep = nn<W?nn:W;
      memset(cnts,0,sizeof cnts);
      for(int i=0;i<nn;i++)cnts[cscore[i]]++;
      int thr=SMAX-1,acc=0;
      while(acc+cnts[thr]<keep){acc+=cnts[thr];thr--;}
      int nk=0;
      for(int i=0;i<nn&&nk<keep;i++){
        int sc=cscore[i];
        if(sc>thr){ cpar[nk]=cpar[i];cver[nk]=cver[i];cscore[nk]=sc;nk++; }
      }
      for(int i=0;i<nn&&nk<keep;i++){
        if(cscore[i]==thr){cpar[nk]=cpar[i];cver[nk]=cver[i];cscore[nk]=cscore[i];nk++;}
      }
      /* materialize */
      for(int k=0;k<nk;k++){
        State*d=&beam2[k];
        memcpy(d,&beam[cpar[k]],sizeof(State));
        int w=cver[k];
        d->path[d->m]=w;d->m++;addv(d,w);
      }
      State*tp=beam;beam=beam2;beam2=tp;
      nb=nk;
      int m=beam[0].m;
      if(m>best){best=m;for(int ii=0;ii<m;ii++)bestpath[ii]=beam[0].path[ii];savebest();}
    }
  }
  printf("FINAL %d runs %d (W %d noise %d tag %d)\n",best,runs,W,noise,tag);
  return 0;
}
