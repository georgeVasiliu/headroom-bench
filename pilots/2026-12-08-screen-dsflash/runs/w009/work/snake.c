#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)

static int nbrs[N][6];
static int pathv[N], inpath[N], cnt[N], isfree[N];
static int bestv[N], bestlen=0;
static long long nodes=0, nodebudget=0;
static double tstart,tlimit;
static unsigned long long rngstate=88172645463325252ULL;
static int stopflag=0;

static inline unsigned long long rnd(void){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate; }
static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

static int freecnt;

static void savebest(void){
  FILE*f=fopen("/work/best.txt","w");
  for(int i=0;i<bestlen;i++){
    int id=bestv[i]; int z=id%NZ; int t=id/NZ; int y=t%NY; int x=t/NY;
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
}

/* push vertex v (must be valid extension or first) */
static inline void push(int v,int len){
  pathv[len]=v; inpath[v]=len;
  if(isfree[v]){isfree[v]=0;freecnt--;}
  for(int k=0;k<6;k++){int w=nbrs[v][k]; if(inpath[w]<0){ if(cnt[w]==0){isfree[w]=0;freecnt--;} cnt[w]++; }}
}
static inline void pop(int v){
  for(int k=0;k<6;k++){int w=nbrs[v][k]; if(inpath[w]<0){ cnt[w]--; if(cnt[w]==0){isfree[w]=1;freecnt++;} }}
  if(cnt[v]==0){isfree[v]=1;freecnt++;}
  inpath[v]=-1;
}

void dfs(int len){
  nodes++;
  if((nodes&1023)==0){ if(now()-tstart>tlimit) stopflag=1; }
  if(stopflag) return;
  if(len>bestlen){ bestlen=len; memcpy(bestv,pathv,sizeof(int)*len); savebest(); }
  if(len==N) { stopflag=1; return; }
  int h=pathv[len-1];
  int cand[6],nc=0;
  for(int k=0;k<6;k++){ int w=nbrs[h][k]; if(inpath[w]<0 && cnt[w]==1) cand[nc++]=w; }
  if(nc==0) return;
  if(len+1+freecnt<=bestlen) return;
  /* score candidates */
  int key[6];
  for(int i=0;i<nc;i++){
    int w=cand[i],t=0;
    for(int k=0;k<6;k++){ int u=nbrs[w][k]; if(inpath[u]<0 && cnt[u]==0) t++; }
    key[i]=t;
  }
  /* sort by key asc (i.e. prefer candidates that destroy few free vertices -> key small) */
  for(int i=1;i<nc;i++){ int c=cand[i],kk=key[i],j=i-1; while(j>=0&&key[j]>kk){cand[j+1]=cand[j];key[j+1]=key[j];j--;} cand[j+1]=c;key[j+1]=kk; }
  /* random tie-break: shuffle within equal keys via random swaps */
  for(int i=0;i<nc-1;i++) if(key[i]==key[i+1] && (rnd()&1)){ int t=cand[i];cand[i]=cand[i+1];cand[i+1]=t; }
  for(int i=0;i<nc;i++){
    push(cand[i],len);
    dfs(len+1);
    pop(cand[i]);
    if(stopflag) return;
    if(nodes>=nodebudget) { stopflag=1; return; }
  }
}

static void initgraph(void){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int id=((x*NY)+y)*NZ+z; int c=0;
    int xs[2]={(x+1)%NX,(x+NX-1)%NX};
    int ys[2]={(y+1)%NY,(y+NY-1)%NY};
    int zs[2]={(z+1)%NZ,(z+NZ-1)%NZ};
    for(int i=0;i<2;i++){ nbrs[id][c++]=((xs[i]*NY)+y)*NZ+z; }
    for(int i=0;i<2;i++){ nbrs[id][c++]=((x*NY)+ys[i])*NZ+z; }
    for(int i=0;i<2;i++){ nbrs[id][c++]=((x*NY)+y)*NZ+zs[i]; }
  }
}

static void resetstate(void){
  for(int i=0;i<N;i++){inpath[i]=-1;cnt[i]=0;isfree[i]=1;}
  freecnt=N;
}

int main(int argc,char**argv){
  double tl = argc>1?atof(argv[1]):5.0;
  if(argc>2) rngstate = strtoull(argv[2],0,10)*2654435761ULL+88172645463325252ULL;
  initgraph();
  tstart=now(); tlimit=tl;
  /* read existing best if any to seed bestlen lower bound? just start */
  /* randomized greedy phase short, then DFS restarts */
  while(!stopflag && now()-tstart<tlimit*0.25){
    resetstate();
    push(0,0);
    int len=1;
    for(;;){
      int h=pathv[len-1]; int cand[6],nc=0;
      for(int k=0;k<6;k++){int w=nbrs[h][k]; if(inpath[w]<0&&cnt[w]==1) cand[nc++]=w;}
      if(nc==0) break;
      /* pick best key with randomness */
      int bi=0,bk=-1;
      for(int i=0;i<nc;i++){int w=cand[i],t=0;for(int k=0;k<6;k++){int u=nbrs[w][k];if(inpath[u]<0&&cnt[u]==0)t++;} if(t>bk||(t==bk&&(rnd()&3)==0)){bk=t;bi=i;}}
      push(cand[bi],len); len++;
    }
    if(len>bestlen){bestlen=len;memcpy(bestv,pathv,sizeof(int)*len);savebest();}
    for(int i=0;i<len;i++) pop(pathv[len-1-i]);
  }
  /* DFS with node budget restarts */
  while(!stopflag && now()-tstart<tlimit){
    resetstate();
    /* start from best prefix of random length then continue */
    int plen=0;
    if(bestlen>0){
      int lo = bestlen>12? bestlen-12 : 0;
      plen = lo + (int)(rnd()%(unsigned)(bestlen-lo+1));
      if(plen>bestlen) plen=bestlen;
    }
    /* randomize start vertex if plen==0, else use best prefix translated? keep as is */
    if(plen==0){
      for(int i=0;i<plen;i++) push(bestv[i],i);
      int v0 = (int)(rnd()%N);
      push(v0,plen); plen++;
    } else {
      for(int i=0;i<plen;i++) push(bestv[i],i);
    }
    nodebudget = nodes + 2000000;
    dfs(plen);
    for(int i=plen-1;i>=0;i--) pop(pathv[i]);
  }
  fprintf(stderr,"best=%d nodes=%lld\n",bestlen,nodes);
  printf("%d\n",bestlen);
  return 0;
}
