#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)
#define MAXL N

int nbr[N][6];
int path[MAXL+2], plen;
int posn[N];
char inpath[N];
unsigned char cnt[N];
int bestpath[MAXL+2], bestlen=0;
char *outfile;

static inline int vidx(int x,int y,int z){ return (x*NY+y)*NZ+z; }
void getcoords(int v,int*c){ c[0]=v/(NY*NZ); c[1]=(v/NZ)%NY; c[2]=v%NZ; }

unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long rnd(){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate;}
static inline int rndint(int n){ return (int)(rnd()%(unsigned long long)n); }

void build(void){
  int c[3],d[3];
  for(int v=0;v<N;v++){
    getcoords(v,c); int k=0;
    for(int a=0;a<3;a++) for(int s=-1;s<=1;s+=2){
      d[0]=c[0];d[1]=c[1];d[2]=c[2];
      int dims[3]={NX,NY,NZ};
      d[a]=(d[a]+s+dims[a])%dims[a];
      nbr[v][k++]=vidx(d[0],d[1],d[2]);
    }
  }
}

void savebest(void){
  FILE*f=fopen(outfile,"w");
  for(int i=0;i<bestlen;i++){int c[3];getcoords(bestpath[i],c);fprintf(f,"%d %d %d\n",c[0],c[1],c[2]);}
  fclose(f);
}

static inline void addtail(int u){
  inpath[u]=1; posn[u]=plen; path[plen++]=u;
  for(int i=0;i<6;i++) cnt[nbr[u][i]]++;
}
static inline void addhead(int u){
  inpath[u]=1;
  memmove(path+1,path,sizeof(int)*plen);
  path[0]=u; plen++;
  for(int i=0;i<plen;i++) posn[path[i]]=i;
  for(int i=0;i<6;i++) cnt[nbr[u][i]]++;
}
static inline void rmtail(void){
  int u=path[--plen]; inpath[u]=0;
  for(int i=0;i<6;i++) cnt[nbr[u][i]]--;
}
static inline void rmhead(void){
  int u=path[0]; inpath[u]=0;
  memmove(path,path+1,sizeof(int)*(plen-1)); plen--;
  for(int i=0;i<plen;i++) posn[path[i]]=i;
  for(int i=0;i<6;i++) cnt[nbr[u][i]]--;
}

int cand[8];
int gather(int endv){
  int n=0;
  for(int i=0;i<6;i++){int u=nbr[endv][i]; if(!inpath[u]&&cnt[u]==1) cand[n++]=u;}
  return n;
}
int score(int u){
  int s=0;
  for(int i=0;i<6;i++){int w=nbr[u][i]; if(!inpath[w]&&cnt[w]==1) s++;}
  return s;
}
int pick(int n){ /* Warnsdorff: min score, random tie */
  if(n==1) return cand[0];
  int bs=99, bi=-1, ties=0;
  for(int i=0;i<n;i++){int s=score(cand[i]); if(s<bs){bs=s;bi=i;ties=1;} else if(s==bs) ties++;}
  if(ties>1 && rndint(100)<15){ int t=rndint(ties); for(int i=0;i<n;i++){ if(score(cand[i])==bs){ if(t==0) return cand[i]; t--; } } }
  return cand[bi];
}
void extend(void){
  while(1){
    int e0 = rndint(2);
    int done=0;
    for(int t=0;t<2;t++){
      int which=(t==0)?e0:1-e0;
      int endv = which? path[plen-1] : path[0];
      int n=gather(endv);
      if(n>0){ int u=pick(n); if(which) addtail(u); else addhead(u); done=1; break; }
    }
    if(!done) break;
  }
}

void copybest(void){
  plen=bestlen; memcpy(path,bestpath,sizeof(int)*plen);
  memset(inpath,0,N); memset(cnt,0,N);
  for(int i=0;i<plen;i++){ posn[path[i]]=i; inpath[path[i]]=1; }
  for(int i=0;i<plen;i++){ int u=path[i]; for(int j=0;j<6;j++) cnt[nbr[u][j]]++; }
}

int main(int argc,char**argv){
  double timelimit = argc>1? atof(argv[1]) : 10.0;
  unsigned long long seed = argc>2? strtoull(argv[2],0,10) : 12345;
  outfile = argc>3? argv[3] : "/work/best.txt";
  rngstate = seed*2654435761ULL+88172645463325252ULL;
  if(!rngstate) rngstate=1;
  build();
  clock_t t0=clock();
  long long iters=0;
  int K=8;
  int sinceimp=0;
  int start=rndint(N);
  // init from random start
  memset(inpath,0,N);memset(cnt,0,N);plen=0; addtail(start);
  while(1){
    extend();
    if(plen>bestlen){ bestlen=plen; memcpy(bestpath,path,sizeof(int)*plen); savebest(); sinceimp=0; }
    else sinceimp++;
    iters++;
    if((iters&255)==0){
      double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
      if(el>timelimit) break;
    }
    // kick
    int k=1+rndint(K);
    int which=rndint(2);
    if(which){ if(k>=plen) k=plen-1; for(int i=0;i<k;i++) rmtail(); }
    else { if(k>=plen) k=plen-1; for(int i=0;i<k;i++) rmhead(); }
    if(sinceimp>60){ copybest(); sinceimp=0; K = 4+rndint(24); }
    else if(sinceimp>25 && rndint(3)==0){ copybest(); }
  }
  fprintf(stderr,"best %d iters %lld\n",bestlen,iters);
  savebest();
  return 0;
}
