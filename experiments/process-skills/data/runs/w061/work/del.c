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

static int deg[N]; static unsigned char alive[N];
static int bucket[7][N]; static int bcnt[7];

static int mode; /* 0: maxdeg random tie; 1: proportional; 2: maxdeg but prefer small comps */
static int compid[N]; static int csize[N];

int main(int argc,char**argv){
  double secs=argc>1?atof(argv[1]):5.0;
  mode=argc>2?atoi(argv[2]):0;
  rngstate=(argc>3?(unsigned)atoi(argv[3]):1)*2654435761u+7;
  build();
  clock_t t0=clock();
  long long runs=0;
  int bestlen=0;
  while(((double)(clock()-t0)/CLOCKS_PER_SEC)<secs){
    for(int i=0;i<N;i++){deg[i]=6;alive[i]=1;}
    int remaining=N;
    while(1){
      /* find max deg among alive */
      int md=0;
      for(int i=0;i<N;i++) if(alive[i]&&deg[i]>md) md=deg[i];
      if(md<=2) break;
      /* collect candidates with deg==md */
      int cand[N],nc=0;
      for(int i=0;i<N;i++) if(alive[i]&&deg[i]==md) cand[nc++]=i;
      int pick;
      if(mode==0) pick=cand[rnd()%nc];
      else {
        /* prefer to delete from smaller components: compute components */
        int cid[N]; for(int i=0;i<N;i++) cid[i]=-1;
        int cs[N],ncomp=0; int q[N];
        for(int i=0;i<N;i++) if(alive[i]&&cid[i]<0){
          int qh=0,qt=0; q[qt++]=i; cid[i]=ncomp; int c=0;
          while(qh<qt){int u=q[qh++];c++;for(int k=0;k<6;k++){int w=nbr[u][k]; if(alive[w]&&cid[w]<0){cid[w]=ncomp;q[qt++]=w;}}}
          cs[ncomp++]=c;
        }
        int bi=-1,bs=1<<30;
        for(int i=0;i<nc;i++){ int s=cs[cid[cand[i]]]; if(s<bs||(s==bs&&(rnd()&1))){bs=s;bi=i;} }
        pick=cand[bi];
      }
      alive[pick]=0; remaining--;
      for(int k=0;k<6;k++){int w=nbr[pick][k]; if(alive[w]) deg[w]--;}
    }
    /* find components; for each compute longest path (components are paths or cycles) */
    int cid[N]; for(int i=0;i<N;i++) cid[i]=-1;
    int ncomp=0; int startv[N], csz[N], cedges[N];
    int q[N];
    for(int i=0;i<N;i++) if(alive[i]&&cid[i]<0){
      int qh=0,qt=0; q[qt++]=i; cid[i]=ncomp; int c=0,e=0;
      while(qh<qt){int u=q[qh++];c++;for(int k=0;k<6;k++){int w=nbr[u][k]; if(alive[w]){ if(cid[w]<0){cid[w]=ncomp;q[qt++]=w;} }}}
      for(int j=0;j<qt;j++) e+=deg[q[j]];
      startv[ncomp]=i; csz[ncomp]=c; cedges[ncomp]=e/2; ncomp++;
    }
    for(int c=0;c<ncomp;c++){
      int len = (cedges[c]==csz[c]) ? csz[c]-1 : csz[c]; /* cycle -> drop one */
      if(len>bestlen){
        /* extract actual path: walk from an endpoint */
        bestlen=len;
        /* find a vertex of degree<=1 in comp; if cycle pick any then break */
        int st=-1;
        for(int i=0;i<N;i++) if(cid[i]==c&&deg[i]<=1){st=i;break;}
        int cyc=0;
        if(st<0){ cyc=1; for(int i=0;i<N;i++) if(cid[i]==c){st=i;break;} }
        int pv=-1,cv=st,cnt=0;
        while(cv>=0&&cnt<len){
          bestpath[cnt++]=cv;
          int nx=-1;
          for(int k=0;k<6;k++){int w=nbr[cv][k]; if(alive[w]&&cid[w]==c&&w!=pv){ if(cyc&&cnt==1&&w==st) continue; nx=w;break;}}
          pv=cv; cv=nx;
        }
        if(cnt>best){best=cnt;savebest();}
      }
    }
    runs++;
  }
  fprintf(stderr,"best=%d bestlen=%d runs=%lld mode=%d\n",best,bestlen,runs,mode);
  return 0;
}
