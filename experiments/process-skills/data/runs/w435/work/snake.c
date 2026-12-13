#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)

static int nbr[N][6];
static int used[N], blocked[N];
static int P[3*N];
static int head, tail;
static int bestlen = 0;
static int bestpath[N];
static long long nodes = 0, nodeLimit = 0;
static double tlimit;
static struct timespec t0;
static unsigned int rngstate = 12345u;
static int abortFlag = 0;

static double elapsed(void){
  struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t);
  return (t.tv_sec-t0.tv_sec)+(t.tv_nsec-t0.tv_nsec)/1e9;
}
static inline int idx(int x,int y,int z){ return (x*NY+y)*NZ+z; }
static inline unsigned int rnd(void){ rngstate = rngstate*1664525u+1013904223u; return rngstate>>8; }

static void build(void){
  int x,y,z;
  for(x=0;x<NX;x++)for(y=0;y<NY;y++)for(z=0;z<NZ;z++){
    int v=idx(x,y,z); int k=0;
    nbr[v][k++]=idx((x+1)%NX,y,z);
    nbr[v][k++]=idx((x+NX-1)%NX,y,z);
    nbr[v][k++]=idx(x,(y+1)%NY,z);
    nbr[v][k++]=idx(x,(y+NY-1)%NY,z);
    nbr[v][k++]=idx(x,y,(z+1)%NZ);
    nbr[v][k++]=idx(x,y,(z+NZ-1)%NZ);
  }
}

static void saveBest(void){
  FILE*f=fopen("/work/best.txt","w");
  for(int i=0;i<bestlen;i++){int v=bestpath[i];fprintf(f,"%d %d %d\n", v/(NY*NZ), (v/NZ)%NY, v%NZ);}
  fclose(f);
  printf("best %d at t=%.2f nodes=%lld\n", bestlen, elapsed(), nodes); fflush(stdout);
}

static void dfs(void){
  if(nodes++ > nodeLimit) return;
  if((nodes & 8191)==0 && elapsed()>tlimit) { abortFlag=1; return; }
  int mv[12], mvend[12], mvscore[12]; unsigned int key[12];
  int nm=0;
  int e1=P[tail], e2=P[head];
  for(int k=0;k<6;k++){
    int u=nbr[e1][k];
    if(!used[u] && blocked[u]==1){
      int s=0;
      for(int j=0;j<6;j++){int w=nbr[u][j]; if(!used[w]&&blocked[w]==0) s++;}
      mv[nm]=u; mvend[nm]=1; mvscore[nm]=s; key[nm]=rnd(); nm++;
    }
  }
  if(e1!=e2) for(int k=0;k<6;k++){
    int u=nbr[e2][k];
    if(!used[u] && blocked[u]==1){
      int s=0;
      for(int j=0;j<6;j++){int w=nbr[u][j]; if(!used[w]&&blocked[w]==0) s++;}
      mv[nm]=u; mvend[nm]=0; mvscore[nm]=s; key[nm]=rnd(); nm++;
    }
  }
  if(nm==0){
    int len=tail-head+1;
    if(len>bestlen){ bestlen=len; memcpy(bestpath,P+head,len*sizeof(int)); saveBest(); }
    return;
  }
  for(int i=1;i<nm;i++){
    int a=mv[i],b=mvend[i],c=mvscore[i]; unsigned int d=key[i]; int j=i-1;
    while(j>=0 && (mvscore[j]>c || (mvscore[j]==c && key[j]>d))){
      mv[j+1]=mv[j]; mvend[j+1]=mvend[j]; mvscore[j+1]=mvscore[j]; key[j+1]=key[j]; j--;
    }
    mv[j+1]=a; mvend[j+1]=b; mvscore[j+1]=c; key[j+1]=d;
  }
  for(int i=0;i<nm;i++){
    int w=mv[i];
    used[w]=1; for(int j=0;j<6;j++) blocked[nbr[w][j]]++;
    if(mvend[i]){ P[++tail]=w; dfs(); tail--; }
    else { P[--head]=w; dfs(); head++; }
    used[w]=0; for(int j=0;j<6;j++) blocked[nbr[w][j]]--;
    if(abortFlag) return;
    if(nodes>nodeLimit) return;
  }
}

static void setupFromPath(int len, int *path){
  memset(used,0,sizeof(used)); memset(blocked,0,sizeof(blocked));
  head = N; tail = N-1;
  for(int i=0;i<len;i++){
    int w=path[i];
    used[w]=1; for(int j=0;j<6;j++) blocked[nbr[w][j]]++;
    P[++tail]=w;
  }
}

int main(int argc,char**argv){
  build();
  clock_gettime(CLOCK_MONOTONIC,&t0);
  tlimit = argc>1?atof(argv[1]):10.0;
  long long baseLimit = argc>2?atoll(argv[2]):200000;
  rngstate = argc>3?(unsigned)atoi(argv[3]):12345u;
  int tries=0;
  while(!abortFlag && elapsed()<tlimit){
    tries++;
    if(bestlen>=3 && (rnd()%100)<70){
      int keep = bestlen - (int)(rnd()% (unsigned)(bestlen/3+1));
      if(keep<1) keep=1;
      setupFromPath(keep,bestpath);
    } else {
      int v = (int)(rnd()%N);
      setupFromPath(1,&v);
    }
    nodes = 0; nodeLimit = baseLimit;
    dfs();
  }
  printf("done tries=%d best=%d\n",tries,bestlen);
  return 0;
}
