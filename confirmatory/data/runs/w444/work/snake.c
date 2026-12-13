#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAXN 1024
static int D0,D1,D2,N;
static int nbr[MAXN][6];
static int used[MAXN], cnt[MAXN], cntZero;
static int buf[2*MAXN], lo, hi;
static int bestPath[MAXN], bestLen;
static long long nodes, nodeLimit;
static double t0, timeLimit;
static int strong;
static unsigned long long rngstate;
static int stamp[MAXN], stampv, queue_[MAXN];
static int stopFlag;

static inline unsigned long long rnd(void){
  rngstate ^= rngstate << 13; rngstate ^= rngstate >> 7; rngstate ^= rngstate << 17;
  return rngstate;
}

static double now(void){ return (double)clock()/CLOCKS_PER_SEC; }

static void build(void){
  N=D0*D1*D2;
  int s1=D1*D2, s2=D2;
  for(int x=0;x<D0;x++)for(int y=0;y<D1;y++)for(int z=0;z<D2;z++){
    int v=x*s1+y*s2+z, p=0;
    nbr[v][p++]=((x+1)%D0)*s1+y*s2+z;
    nbr[v][p++]=((x-1+D0)%D0)*s1+y*s2+z;
    nbr[v][p++]=x*s1+((y+1)%D1)*s2+z;
    nbr[v][p++]=x*s1+((y-1+D1)%D1)*s2+z;
    nbr[v][p++]=x*s1+y*s2+((z+1)%D2);
    nbr[v][p++]=x*s1+y*s2+((z-1+D2)%D2);
  }
}

static void saveBest(void){
  int k=hi-lo+1;
  bestLen=k;
  for(int i=0;i<k;i++) bestPath[i]=buf[lo+i];
}

static inline void addv(int v){
  used[v]=1;
  if(cnt[v]==0) cntZero--;
  for(int i=0;i<6;i++){ int w=nbr[v][i]; if(!used[w]){ if(cnt[w]==0) cntZero--; cnt[w]++; } }
}
static inline void remv(int v){
  used[v]=0;
  if(cnt[v]==0) cntZero++;
  for(int i=0;i<6;i++){ int w=nbr[v][i]; if(!used[w]){ cnt[w]--; if(cnt[w]==0) cntZero++; } }
}

/* strong bound: BFS from e over set {unused with cnt<=1} plus {e1,e2} */
static int strongCount(int e1,int e2,int e){
  stampv++;
  int qh=0,qt=0,res=0;
  stamp[e]=stampv; queue_[qt++]=e;
  while(qh<qt){
    int v=queue_[qh++];
    for(int i=0;i<6;i++){
      int w=nbr[v][i];
      if(stamp[w]==stampv) continue;
      if(used[w]){ if(w==e1||w==e2){ stamp[w]=stampv; queue_[qt++]=w; } continue; }
      if(cnt[w]>1) continue;
      stamp[w]=stampv; queue_[qt++]=w; res++;
    }
  }
  return res;
}

static void dfs(void){
  int k=hi-lo+1;
  if(k>bestLen){ saveBest(); }
  if((++nodes & 0xFFFFF)==0){
    if(now()-t0>timeLimit){ stopFlag=1; return; }
  }
  int e1=buf[lo], e2=buf[hi];
  int a1=0,a2=0;
  for(int i=0;i<6;i++){ int w=nbr[e1][i]; if(!used[w]&&cnt[w]==1) a1++; }
  if(e2!=e1) for(int i=0;i<6;i++){ int w=nbr[e2][i]; if(!used[w]&&cnt[w]==1) a2++; }
  int ub=k+cntZero+a1+a2;
  if(ub<=bestLen) return;
  if(strong){
    int r1=strongCount(e1,e2,e1);
    int r2=(e2==e1)?0:strongCount(e1,e2,e2);
    int ub2=k+r1+r2;
    if(ub2<ub) ub=ub2;
    if(ub<=bestLen) return;
  }
  /* candidates at both ends */
  int c1[6],n1=0,c2[6],n2=0;
  for(int i=0;i<6;i++){ int w=nbr[e2][i]; if(!used[w]&&cnt[w]==1) c2[n2++]=w; }
  for(int i=0;i<6;i++){ int w=nbr[e1][i]; if(!used[w]&&cnt[w]==1) c1[n1++]=w; }
  /* random order both lists */
  for(int i=n1-1;i>0;i--){ int j=rnd()%(i+1); int t=c1[i];c1[i]=c1[j];c1[j]=t; }
  for(int i=n2-1;i>0;i--){ int j=rnd()%(i+1); int t=c2[i];c2[i]=c2[j];c2[j]=t; }
  for(int i=0;i<n1;i++){
    int w=c1[i];
    if(used[w]||cnt[w]!=1) continue;
    buf[--lo]=w; addv(w);
    dfs();
    remv(w); lo++;
    if(stopFlag) return;
  }
  for(int i=0;i<n2;i++){
    int w=c2[i];
    if(used[w]||cnt[w]!=1) continue;
    buf[++hi]=w; addv(w);
    dfs();
    remv(w); hi--;
    if(stopFlag) return;
  }
}

int main(int argc,char**argv){
  if(argc<6){ fprintf(stderr,"usage: D0 D1 D2 timelimit seed outfile [strong]\n"); return 1; }
  D0=atoi(argv[1]);D1=atoi(argv[2]);D2=atoi(argv[3]);
  timeLimit=atof(argv[4]);
  rngstate=(unsigned long long)atoll(argv[5])*2654435761ULL+12345ULL;
  const char*out=argv[6];
  strong = (argc>7)?atoi(argv[7]):0;
  build();
  t0=now();
  bestLen=0;
  int restart=0;
  while(now()-t0<timeLimit){
    restart++;
    memset(used,0,sizeof(int)*N); memset(cnt,0,sizeof(int)*N);
    cntZero=N;
    lo=hi=MAXN/2;
    int start=(int)(rnd()%N);
    buf[lo]=start; addv(start);
    stopFlag=0; nodes=0;
    dfs();
    /* write out best */
    FILE*f=fopen(out,"w");
    int s1=D1*D2,s2=D2;
    for(int i=0;i<bestLen;i++){ int v=bestPath[i]; fprintf(f,"%d %d %d\n",v/s1,(v%s1)/s2,v%s2); }
    fclose(f);
    fprintf(stderr,"restart %d best=%d nodes=%lld t=%.1f\n",restart,bestLen,nodes,now()-t0);
    if(bestLen>=N) break;
  }
  return 0;
}
