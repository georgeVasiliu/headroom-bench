#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static int nb[504][6];
static int cnt[504], inP[504];
static int P[1300];
static int lo,hi;
static int bestlen=0, bestpath[1300];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int idx(int x,int y,int z){return (x*8+y)*9+z;}

static void build(void){
  for(int x=0;x<7;x++)for(int y=0;y<8;y++)for(int z=0;z<9;z++){
    int v=idx(x,y,z),k=0;
    nb[v][k++]=idx((x+1)%7,y,z);
    nb[v][k++]=idx((x+6)%7,y,z);
    nb[v][k++]=idx(x,(y+1)%8,z);
    nb[v][k++]=idx(x,(y+7)%8,z);
    nb[v][k++]=idx(x,y,(z+1)%9);
    nb[v][k++]=idx(x,y,(z+8)%9);
  }
}

static void reset(int v){
  memset(cnt,0,sizeof cnt);
  memset(inP,0,sizeof inP);
  lo=hi=650; P[lo]=v; inP[v]=1;
  for(int i=0;i<6;i++) cnt[nb[v][i]]++;
}
static inline void addv(int u,int side){
  inP[u]=1;
  for(int i=0;i<6;i++) cnt[nb[u][i]]++;
  if(side==0) P[++hi]=u; else P[--lo]=u;
}
static inline void remv(int side){
  int u;
  if(side==0){ u=P[hi]; hi--; } else { u=P[lo]; lo++; }
  inP[u]=0;
  for(int i=0;i<6;i++) cnt[nb[u][i]]--;
}
static inline int mlen(void){ return hi-lo+1; }

static int cb[12];
static inline int getcands(int endv){
  int n=0;
  for(int i=0;i<6;i++){ int u=nb[endv][i]; if(!inP[u] && cnt[u]==1) cb[n++]=u; }
  return n;
}

static int fill_greedy(void){
  int added=0;
  int hcand[12],tcand[12];
  for(;;){
    int hc=getcands(P[hi]); int hn=hc; memcpy(hcand,cb,4*hc);
    int tc=getcands(P[lo]); int tn=tc; memcpy(tcand,cb,4*tc);
    if(hn==0 && tn==0) break;
    int side;
    if(hn==0) side=1; else if(tn==0) side=0; else side=(int)(rnd()&1);
    int *cs = side?tcand:hcand; int nc = side?tn:hn; /* side0=hi side1=lo */
    int pick;
    if((int)(rnd()%100) < 40) pick=(int)(rnd()%nc);
    else{
      int bestsc=999,bi=0;
      for(int i=0;i<nc;i++){
        int u=cs[i], sc=0;
        for(int j=0;j<6;j++){ int v=nb[u][j]; if(!inP[v]&&cnt[v]==0) sc++; }
        if(sc<bestsc){bestsc=sc;bi=i;}
        else if(sc==bestsc && (rnd()&1)) bi=i;
      }
      pick=bi;
    }
    addv(cs[pick],side); added++;
  }
  return added;
}

static void save(const char*fn){
  FILE*f=fopen(fn,"w");
  if(!f) return;
  for(int i=0;i<bestlen;i++){
    int v=bestpath[i]; int z=v%9; int y=(v/9)%8; int x=v/72;
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
}

static void setbest(void){
  bestlen=mlen();
  for(int i=0;i<bestlen;i++) bestpath[i]=P[lo+i];
}

static void restorebest(void){
  reset(bestpath[0]);
  for(int i=1;i<bestlen;i++) addv(bestpath[i],1);
}


int main(int argc,char**argv){
  unsigned long long seed = argc>1? strtoull(argv[1],0,10):12345;
  double tl = argc>2? atof(argv[2]):10.0;
  const char*out = argc>3? argv[3]:"best.txt";
  int tol = argc>4? atoi(argv[4]):0;
  rs = seed*6364136223846793005ULL + 1442695040888963407ULL;
  for(int i=0;i<10;i++) rnd();
  build();
  clock_t t0=clock();
  bestlen=0;
  long long iters=0;
  reset((int)(rnd()%504)); fill_greedy(); setbest(); save(out);
  while((double)(clock()-t0)/CLOCKS_PER_SEC < tl){
    iters++;
    int cur=mlen();
    if((int)(rnd()%1000)<3){ reset((int)(rnd()%504)); }
    else {
      int maxr = cur-1; if(maxr>16) maxr=16;
      if(maxr<1) maxr=1;
      int r = 1 + (int)(rnd()%maxr);
      int side=(int)(rnd()&1);
      for(int i=0;i<r;i++) remv(side);
    }
    fill_greedy();
    int nm=mlen();
    if(nm>bestlen){ setbest(); save(out); }
    else if(nm<cur-tol){ restorebest(); }
  }
  fprintf(stderr,"best=%d iters=%lld\n",bestlen,iters);
  return 0;
}
