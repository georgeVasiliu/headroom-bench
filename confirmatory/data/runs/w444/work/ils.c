#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAXN 1024
static int D0,D1,D2,N,s1,s2;
static int nbr[MAXN][6], degv[MAXN];
static int used[MAXN], cnt[MAXN];
static int buf[2*MAXN], lo, hi;
static int bestPath[MAXN], bestLen;
static double t0,timeLimit;
static unsigned long long rs;
static double pScore=0.15, pKick=0.004;
static int maxr=6;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int n){ return (int)(rnd()%(unsigned)n); }
static double now(void){ return (double)clock()/CLOCKS_PER_SEC; }
static int addedList[MAXN], nadded;
static const char* outName;

static void build(void){
  N=D0*D1*D2; s1=D1*D2; s2=D2;
  for(int x=0;x<D0;x++)for(int y=0;y<D1;y++)for(int z=0;z<D2;z++){
    int v=x*s1+y*s2+z, p=0;
    int cand[6]; int nc=0;
    cand[nc++]=((x+1)%D0)*s1+y*s2+z;
    cand[nc++]=((x-1+D0)%D0)*s1+y*s2+z;
    cand[nc++]=x*s1+((y+1)%D1)*s2+z;
    cand[nc++]=x*s1+((y-1+D1)%D1)*s2+z;
    cand[nc++]=x*s1+y*s2+((z+1)%D2);
    cand[nc++]=x*s1+y*s2+((z-1+D2)%D2);
    for(int i=0;i<nc;i++){ if(cand[i]==v) continue; int dup=0; for(int j=0;j<p;j++) if(nbr[v][j]==cand[i]) dup=1; if(!dup) nbr[v][p++]=cand[i]; }
    degv[v]=p;
  }
}
static void writeBest(void){
  FILE*f=fopen(outName,"w");
  for(int i=0;i<bestLen;i++){ int v=bestPath[i]; fprintf(f,"%d %d %d\n",v/s1,(v%s1)/s2,v%s2); }
  fclose(f);
}
static void saveBest(void){
  int k=hi-lo+1; bestLen=k;
  for(int i=0;i<k;i++) bestPath[i]=buf[lo+i];
  writeBest();
}
static inline void addv(int v){
  used[v]=1;
  for(int i=0;i<degv[v];i++){ int w=nbr[v][i]; if(!used[w]) cnt[w]++; }
}
static inline void remv(int v){
  used[v]=0;
  for(int i=0;i<degv[v];i++){ int w=nbr[v][i]; if(!used[w]) cnt[w]--; }
}
static inline int scoreOf(int w){
  int s=0;
  for(int i=0;i<degv[w];i++){ int u=nbr[w][i]; if(!used[u]&&cnt[u]==0) s++; }
  return s;
}
static int cands[2][8], ncand[2];
static void buildCands(int end){
  int e = end? buf[hi] : buf[lo];
  ncand[end]=0;
  for(int i=0;i<degv[e];i++){ int w=nbr[e][i]; if(!used[w]&&cnt[w]==1) cands[end][ncand[end]++]=w; }
}
static void grow(void){
  for(;;){
    buildCands(0); buildCands(1);
    int n0=ncand[0], n1=ncand[1];
    if(n0==0&&n1==0) return;
    int end;
    if(n0==0) end=1; else if(n1==0) end=0; else end=rndint(2);
    int n=ncand[end];
    int pick;
    if(n==1|| (rnd()%1000) < (unsigned)(pScore*1000)){ pick=cands[end][rndint(n)]; }
    else {
      int bs=-1,bc=0; int tmp[8];
      for(int i=0;i<n;i++){ int sc=scoreOf(cands[end][i]); if(sc>bs){bs=sc;tmp[0]=cands[end][i];bc=1;} else if(sc==bs){tmp[bc++]=cands[end][i];} }
      pick=tmp[rndint(bc)];
    }
    if(end==0){ buf[--lo]=pick; } else { buf[++hi]=pick; }
    addv(pick); addedList[nadded++]=pick;
  }
}
int main(int argc,char**argv){
  if(argc<6){ fprintf(stderr,"usage: D0 D1 D2 timelimit seed out [pScore] [maxr]\n"); return 1; }
  D0=atoi(argv[1]);D1=atoi(argv[2]);D2=atoi(argv[3]);
  timeLimit=atof(argv[4]); rs=atoll(argv[5])*6364136223846793005ULL+1442695040888963407ULL;
  outName=argv[6];
  if(argc>7) pScore=atof(argv[7]);
  if(argc>8) maxr=atoi(argv[8]);
  build(); t0=now();
  bestLen=0; nadded=0;
  int curLen=0;
  long long iters=0, accepts=0, kicks=0;
  memset(used,0,sizeof(int)*N); memset(cnt,0,sizeof(int)*N);
  lo=hi=MAXN/2;
  { int st=rndint(N); buf[lo]=st; addv(st); }
  grow();
  curLen=hi-lo+1; saveBest();
  int remv_[MAXN];
  while(now()-t0<timeLimit){
    iters++;
    int r;
    if((rnd()%100000) < (unsigned)(pKick*100000)){ r=2+rndint(curLen/2+1); kicks++; }
    else r=1+rndint(maxr);
    int end=rndint(2);
    int k=hi-lo+1;
    if(r>k-1) r=k-1;
    int lo0=lo, hi0=hi;
    int nrem=0;
    for(int i=0;i<r;i++){
      int v;
      if(end==0){ v=buf[lo]; lo++; } else { v=buf[hi]; hi--; }
      remv_[nrem++]=v; remv(v);
    }
    nadded=0;
    grow();
    int nl=hi-lo+1;
    if(nl>bestLen) saveBest();
    if(nl>=curLen){ curLen=nl; accepts++; }
    else {
      for(int i=nadded-1;i>=0;i--) remv(addedList[i]);
      lo=lo0; hi=hi0;
      for(int i=0;i<nrem;i++){ int v=remv_[i]; if(end==0) buf[lo0+i]=v; else buf[hi0-i]=v; addv(v); }
    }
  }
  writeBest();
  fprintf(stderr,"best=%d iters=%lld accepts=%lld kicks=%lld\n",bestLen,iters,accepts,kicks);
  return 0;
}
