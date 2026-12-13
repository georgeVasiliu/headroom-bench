#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)
static int nbr[N][6];
static inline int vid(int x,int y,int z){return (x*NY+y)*NZ+z;}
static int used[N], cnt[N], tabu[N];
static int dq[2*N];
static int best=0,bestpath[N];
static unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long xr(){rngstate^=rngstate<<13;rngstate^=rngstate>>7;rngstate^=rngstate<<17;return rngstate;}
static inline int rnd(int n){return (int)(xr()%(unsigned long long)n);}
static inline double rndd(){return (xr()>>11)*(1.0/9007199254740992.0);}
static long long nodes=0,budget=0;
static int stopped=0;
static int repairlen=0, repairpath[N];
static int tag=0;
static int bothends=1, randp=10;

static void addv(int u){used[u]=1;for(int i=0;i<6;i++)cnt[nbr[u][i]]++;}
static void remv(int u){used[u]=0;for(int i=0;i<6;i++)cnt[nbr[u][i]]--;}
static inline int isfree(int w){return !used[w]&&!tabu[w]&&cnt[w]==1;}

static void savebest(){
  char tmp[80]; sprintf(tmp,"/work/c/b5_%d_%d.txt",tag,best);
  FILE*f=fopen(tmp,"w");
  for(int i=0;i<best;i++){int v=bestpath[i];int z=v%NZ,y=(v/NZ)%NY,x=v/(NZ*NY);fprintf(f,"%d %d %d\n",x,y,z);}
  fclose(f);
}

static void dfs(int lo,int hi){
  int m=hi-lo;
  if(m>repairlen){repairlen=m;memcpy(repairpath,dq+lo,sizeof(int)*m);}
  if(++nodes>budget){stopped=1;return;}
  int eA=dq[lo],eB=dq[hi-1];
  int e,front;
  if(!bothends){e=eB;front=0;}
  else{
    int nA=0,nB=0;
    for(int i=0;i<6;i++){if(isfree(nbr[eA][i]))nA++;}
    for(int i=0;i<6;i++){if(isfree(nbr[eB][i]))nB++;}
    if(nA==0&&nB==0)return;
    if(nA==0){e=eB;front=0;}
    else if(nB==0){e=eA;front=1;}
    else if(nA<nB){e=eA;front=1;}
    else if(nB<nA){e=eB;front=0;}
    else {front=(xr()&1);e=front?eA:eB;}
  }
  int cand[6],f[6],nc=0;
  for(int i=0;i<6;i++){int w=nbr[e][i];if(isfree(w)){cand[nc++]=w;}}
  if(nc==0)return;
  for(int i=0;i<nc;i++){
    int w=cand[i],c=0;
    for(int j=0;j<6;j++){int x=nbr[w][j];if(!used[x]&&cnt[x]==0)c++;}
    f[i]=c;
  }
  for(int i=0;i<nc;i++){
    int bi=i;
    for(int j=i+1;j<nc;j++){int better=(f[j]<f[bi]); if(f[j]==f[bi])better=(xr()&1); if(better)bi=j;}
    int t=cand[i];cand[i]=cand[bi];cand[bi]=t;t=f[i];f[i]=f[bi];f[bi]=t;
  }
  if(nc>1&&rnd(100)<randp){int k=1+rnd(nc-1);int t=cand[0];cand[0]=cand[k];cand[k]=t;}
  for(int i=0;i<nc;i++){
    int w=cand[i];
    if(front){dq[--lo]=w;addv(w);dfs(lo,hi);remv(w);lo++;}
    else{dq[hi]=w;addv(w);dfs(lo,hi+1);remv(w);}
    if(stopped)return;
  }
}

static void rebuild(int*pp,int m){
  memset(used,0,sizeof used);memset(cnt,0,sizeof cnt);
  for(int i=0;i<m;i++){dq[N+i]=pp[i];addv(pp[i]);}
}

int main(int argc,char**argv){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=vid(x,y,z),k=0;
    nbr[v][k++]=vid((x+1)%NX,y,z);nbr[v][k++]=vid((x+NX-1)%NX,y,z);
    nbr[v][k++]=vid(x,(y+1)%NY,z);nbr[v][k++]=vid(x,(y+NY-1)%NY,z);
    nbr[v][k++]=vid(x,y,(z+1)%NZ);nbr[v][k++]=vid(x,y,(z+NZ-1)%NZ);
  }
  double tlimit=argc>1?atof(argv[1]):10.0;
  budget=argc>2?atoll(argv[2]):500;
  tag=argc>3?atoi(argv[3]):0;
  randp=argc>4?atoi(argv[4]):10;
  if(argc>5)rngstate=(unsigned long long)atoll(argv[5])*2654435761ULL+12345;
  int maxcut=argc>6?atoi(argv[6]):30;
  bothends=argc>7?atoi(argv[7]):1;
  struct timespec t0,t1;clock_gettime(CLOCK_MONOTONIC,&t0);
  /* initial greedy dfs from random start */
  memset(used,0,sizeof used);memset(cnt,0,sizeof cnt);memset(tabu,0,sizeof tabu);
  {int s=rnd(N);dq[N]=s;addv(s);repairlen=0;nodes=0;stopped=0;budget=budget*20;
   dfs(N,N+1);}
  best=repairlen;memcpy(bestpath,repairpath,sizeof(int)*best);savebest();
  rebuild(bestpath,best);
  int m=best;
  int savbuf[N];
  long long moves=0; int sinceimp=0;
  while(1){
    clock_gettime(CLOCK_MONOTONIC,&t1);
    double el=(t1.tv_sec-t0.tv_sec)+1e-9*(t1.tv_nsec-t0.tv_nsec);
    if(el>tlimit)break;
    int lo=N,hi=N+m;
    memcpy(savbuf,dq+lo,sizeof(int)*m);
    int oldlen=m;
    int end=rnd(2);
    int mc=maxcut; if(mc>m-3)mc=m-3; if(mc<1)mc=1;
    int L=1+rnd(mc);
    if(end==0){for(int i=0;i<L;i++){hi--;tabu[dq[hi]]=1;remv(dq[hi]);}}
    else{for(int i=0;i<L;i++){tabu[dq[lo]]=1;remv(dq[lo]);lo++;}}
    repairlen=hi-lo;memcpy(repairpath,dq+lo,sizeof(int)*(hi-lo));
    nodes=0;stopped=0;
    dfs(lo,hi);
    moves++;
    for(int i=0;i<N;i++)tabu[i]=0;
    int nl=repairlen;
    if(nl>best){best=nl;memcpy(bestpath,repairpath,sizeof(int)*nl);savebest();sinceimp=0;}
    else sinceimp++;
    int accept = (nl>=oldlen);
    if(!accept && nl>=oldlen-2 && rndd()<0.05) accept=1;
    if(accept){m=nl;rebuild(repairpath,nl);}
    else{m=oldlen;rebuild(savbuf,oldlen);}
    if(sinceimp>3000){m=best;rebuild(bestpath,best);sinceimp=0;}
  }
  printf("FINAL %d moves %lld (tag %d budget %lld randp %d maxcut %d both %d)\n",best,moves,tag,budget,randp,maxcut,bothends);
  return 0;
}
