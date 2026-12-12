#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAXV 2000
static int DIM[3];
static int N;
static int nbr[MAXV][6];
static int deg[MAXV];
static int used[MAXV], blocked[MAXV];
static int cntAvail;
static int P[3*MAXV];
static int head, tail;
static int bestlen = 0;
static int bestpath[MAXV];
static long long nodes = 0, nodeLimit = 0;
static double tlimit;
static struct timespec t0;
static unsigned int rngstate = 12345u;
static int abortFlag = 0;
static long long totalNodes=0;
/* pool of good paths */
#define POOL 32
static int pool[POOL][MAXV];
static int poollen[POOL];
static int npool = 0;

static double elapsed(void){
  struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t);
  return (t.tv_sec-t0.tv_sec)+(t.tv_nsec-t0.tv_nsec)/1e9;
}
static inline unsigned int rnd(void){ rngstate = rngstate*1664525u+1013904223u; return rngstate>>8; }

static void build(void){
  N = DIM[0]*DIM[1]*DIM[2];
  for(int v=0;v<N;v++) deg[v]=0;
  int c[3], w[3];
  for(int v=0;v<N;v++){
    int r=v; for(int k=2;k>=0;k--){ c[k]=r%DIM[k]; r/=DIM[k]; }
    for(int k=0;k<3;k++) for(int d=-1;d<=1;d+=2){
      if(DIM[k]<=2) continue;
      for(int j=0;j<3;j++) w[j]=c[j];
      w[k]=(w[k]+d+DIM[k])%DIM[k];
      int u=(w[0]*DIM[1]+w[1])*DIM[2]+w[2];
      nbr[v][deg[v]++]=u;
    }
    if(DIM[0]==2){ for(int j=0;j<3;j++) w[j]=c[j]; w[0]=1-c[0]; int u=(w[0]*DIM[1]+w[1])*DIM[2]+w[2]; nbr[v][deg[v]++]=u; }
    if(DIM[1]==2){ for(int j=0;j<3;j++) w[j]=c[j]; w[1]=1-c[1]; int u=(w[0]*DIM[1]+w[1])*DIM[2]+w[2]; nbr[v][deg[v]++]=u; }
    if(DIM[2]==2){ for(int j=0;j<3;j++) w[j]=c[j]; w[2]=1-c[2]; int u=(w[0]*DIM[1]+w[1])*DIM[2]+w[2]; nbr[v][deg[v]++]=u; }
  }
}

static void saveBest(void){
  FILE*f=fopen("/work/best.txt","w");
  for(int i=0;i<bestlen;i++){int v=bestpath[i];
    fprintf(f,"%d %d %d\n", v/(DIM[1]*DIM[2]), (v/DIM[2])%DIM[1], v%DIM[2]);}
  fclose(f);
  printf("best %d at t=%.2f nodes=%lld\n", bestlen, elapsed(), totalNodes); fflush(stdout);
}

static void addToPool(int len,int*path){
  if(npool<POOL){ memcpy(pool[npool],path,len*sizeof(int)); poollen[npool]=len; npool++; return; }
  int worst=0; for(int i=1;i<POOL;i++) if(poollen[i]<poollen[worst]) worst=i;
  if(len>poollen[worst]){ memcpy(pool[worst],path,len*sizeof(int)); poollen[worst]=len; }
}

static int scoreOnward(int u){
  int s=0;
  for(int j=0;j<deg[u];j++){int w=nbr[u][j]; if(!used[w]&&blocked[w]==0) s++;}
  return s;
}

static void dfs(void){
  if(nodes++ > nodeLimit) return;
  totalNodes++;
  if((nodes & 16383)==0 && elapsed()>tlimit) { abortFlag=1; return; }
  int len=tail-head+1;
  if(len + cntAvail <= bestlen) return;   /* admissible bound */
  int mv[16], mvend[16], mvscore[16]; unsigned int key[16];
  int nm=0;
  int e1=P[tail], e2=P[head];
  for(int k=0;k<deg[e1];k++){
    int u=nbr[e1][k];
    if(!used[u] && blocked[u]==1){ mv[nm]=u; mvend[nm]=1; mvscore[nm]=scoreOnward(u); key[nm]=rnd(); nm++; }
  }
  if(e1!=e2) for(int k=0;k<deg[e2];k++){
    int u=nbr[e2][k];
    if(!used[u] && blocked[u]==1){ mv[nm]=u; mvend[nm]=0; mvscore[nm]=scoreOnward(u); key[nm]=rnd(); nm++; }
  }
  if(nm==0){
    if(len>bestlen){ bestlen=len; memcpy(bestpath,P+head,len*sizeof(int)); saveBest(); addToPool(len,bestpath); }
    else if(len>=bestlen-2) addToPool(len,P+head);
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
    used[w]=1; cntAvail--;
    for(int j=0;j<deg[w];j++){ int u=nbr[w][j]; if(!used[u]){ if(blocked[u]==1) cntAvail--; blocked[u]++; } }
    if(mvend[i]){ P[++tail]=w; dfs(); tail--; }
    else { P[--head]=w; dfs(); head++; }
    for(int j=0;j<deg[w];j++){ int u=nbr[w][j]; if(!used[u]){ blocked[u]--; if(blocked[u]==1) cntAvail++; } }
    used[w]=0; cntAvail++;
    if(abortFlag) return;
    if(nodes>nodeLimit) return;
  }
}

static void setupFromPath(int len, int *path){
  memset(used,0,sizeof(int)*N); memset(blocked,0,sizeof(int)*N);
  head = MAXV; tail = MAXV-1;
  for(int i=0;i<len;i++){
    int w=path[i];
    used[w]=1; for(int j=0;j<deg[w];j++) blocked[nbr[w][j]]++;
    P[++tail]=w;
  }
  cntAvail=0;
  for(int v=0;v<N;v++) if(!used[v] && blocked[v]<=1) cntAvail++;
}

int main(int argc,char**argv){
  DIM[0]=argc>1?atoi(argv[1]):7;
  DIM[1]=argc>2?atoi(argv[2]):8;
  DIM[2]=argc>3?atoi(argv[3]):9;
  tlimit = argc>4?atof(argv[4]):10.0;
  long long baseLimit = argc>5?atoll(argv[5]):200000;
  rngstate = argc>6?(unsigned)atoi(argv[6]):12345u;
  int poolPct = argc>7?atoi(argv[7]):70;
  build();
  clock_gettime(CLOCK_MONOTONIC,&t0);
  int tries=0;
  while(!abortFlag && elapsed()<tlimit){
    tries++;
    int usePool = (npool>0) && ((int)(rnd()%100)<poolPct);
    if(usePool){
      int pi=(int)(rnd()%(unsigned)npool);
      int keep = poollen[pi] - (int)(rnd()% (unsigned)(poollen[pi]/3+1));
      if(keep<1) keep=1;
      setupFromPath(keep,pool[pi]);
    } else {
      int v = (int)(rnd()%N);
      setupFromPath(1,&v);
    }
    nodes = 0; nodeLimit = baseLimit;
    dfs();
  }
  printf("done tries=%d best=%d nodes=%lld\n",tries,bestlen,totalNodes);
  return 0;
}
