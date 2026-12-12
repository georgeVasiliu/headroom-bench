#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)
#define WMAX 4000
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
  int score;
} State;

static State *beam, *nextb, *tmp;
static int best=0,bestpath[N];
static int tag=0;
static int q[N],stamp=0,markstamp[N];

static void savebest(){
  char tmp2[80];sprintf(tmp2,"/work/c/bb_%d_%d.txt",tag,best);
  FILE*f=fopen(tmp2,"w");
  for(int i=0;i<best;i++){int v=bestpath[i];int z=v%NZ,y=(v/NZ)%NY,x=v/(NZ*NY);fprintf(f,"%d %d %d\n",x,y,z);}
  fclose(f);
}
static inline void addv(State*s,int u){s->used[u]=1;for(int i=0;i<6;i++)s->cnt[nbr[u][i]]++;}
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
  int W=argc>2?atoi(argv[2]):300;
  tag=argc>3?atoi(argv[3]):0;
  if(argc>4)rngstate=(unsigned long long)atoll(argv[4])*2654435761ULL+12345;
  int noisep=argc>5?atoi(argv[5]):0;
  beam=malloc(sizeof(State)*WMAX);
  nextb=malloc(sizeof(State)*(WMAX*7));
  tmp=malloc(sizeof(State));
  struct timespec t0,t1;clock_gettime(CLOCK_MONOTONIC,&t0);
  int runs=0;
  while(1){
    clock_gettime(CLOCK_MONOTONIC,&t1);
    double el=(t1.tv_sec-t0.tv_sec)+1e-9*(t1.tv_nsec-t0.tv_nsec);
    if(el>tlimit)break;
    runs++;
    /* init beam: single start vertex */
    int nb=1;
    State*s=&beam[0];
    memset(s->cnt,0,sizeof s->cnt);memset(s->used,0,sizeof s->used);
    int st=rnd(N);
    s->path[0]=st;s->m=1;addv(s,st);
    int done=0;
    while(!done){
      int nn=0;
      for(int i=0;i<nb;i++){
        State*s=&beam[i];
        int e=s->path[s->m-1];
        for(int j=0;j<6;j++){
          int w=nbr[e][j];
          if(!s->used[w]&&s->cnt[w]==1){
            if(nn<WMAX*7){
              State*t=&nextb[nn];
              memcpy(t,s,sizeof(State));
              t->path[t->m]=w;t->m++;addv(t,w);
              int r=reach(t,w);
              t->score = r*16 + (noisep? rnd(noisep):0);
              nn++;
            }
          }
        }
      }
      if(nn==0)break;
      /* select best W by score (simple partial selection) */
      int keep = nn<W?nn:W;
      for(int i=0;i<keep;i++){
        int bi=i;
        for(int j=i+1;j<nn;j++){ if(nextb[j].score>nextb[bi].score) bi=j; }
        if(bi!=i){ State t=nextb[i]; nextb[i]=nextb[bi]; nextb[bi]=t; }
      }
      nb=keep;
      memcpy(beam,nextb,sizeof(State)*nb);
      int m=beam[0].m;
      if(m>best){best=m;memcpy(bestpath,beam[0].path,sizeof(int)*m);savebest();}
    }
  }
  printf("FINAL %d runs %d (W %d noise %d tag %d)\n",best,runs,W,noisep,tag);
  return 0;
}
