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
  memset(cnt,0,sizeof cnt); memset(inP,0,sizeof inP);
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

static int opS[6000],opV[6000],nops;
static int cb[12];
static inline int getcands(int endv,int*out){
  int n=0;
  for(int i=0;i<6;i++){ int u=nb[endv][i]; if(!inP[u] && cnt[u]==1) out[n++]=u; }
  return n;
}
/* deterministic Warnsdorff rollout */
static void rollout(void){
  int hc[12],tc[12];
  for(;;){
    int hn=getcands(P[hi],hc);
    int tn=getcands(P[lo],tc);
    if(hn==0&&tn==0) return;
    int side; int *cs; int nc;
    if(hn==0){ side=1; cs=tc; nc=tn; }
    else if(tn==0){ side=0; cs=hc; nc=hn; }
    else if(hn>=tn){ side=0; cs=hc; nc=hn; }
    else { side=1; cs=tc; nc=tn; }
    int bestsc=999,bi=0;
    for(int i=0;i<nc;i++){
      int u=cs[i],sc=0;
      for(int j=0;j<6;j++){ int v=nb[u][j]; if(!inP[v]&&cnt[v]==0) sc++; }
      if(sc<bestsc||(sc==bestsc&&u<cs[bi])){bestsc=sc;bi=i;}
    }
    int u=cs[bi];
    addv(u,side); opS[nops]=side; opV[nops]=u; nops++;
  }
}
static void undo(int mark){
  while(nops>mark){ nops--; remv(opS[nops]); }
}
static void save(const char*fn){
  FILE*f=fopen(fn,"w"); if(!f) return;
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

int main(int argc,char**argv){
  unsigned long long seed = argc>1? strtoull(argv[1],0,10):1;
  double tl = argc>2? atof(argv[2]):10.0;
  const char*out = argc>3? argv[3]:"best.txt";
  rs = seed*6364136223846793005ULL+1442695040888963407ULL;
  for(int i=0;i<10;i++) rnd();
  build();
  clock_t t0=clock();
  long long runs=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < tl){
    runs++;
    reset((int)(rnd()%504)); nops=0;
    for(;;){
      int hc[12],tc[12];
      int hn=getcands(P[hi],hc);
      int tn=getcands(P[lo],tc);
      if(hn==0&&tn==0) break;
      int bestVal=-1, bestSide=-1, bestU=-1;
      for(int s=0;s<2;s++){
        int nc = s?tn:hn; int*cs = s?tc:hc;
        for(int i=0;i<nc;i++){
          int mark=nops;
          addv(cs[i],s); opS[nops]=s; opV[nops]=cs[i]; nops++;
          rollout();
          int val=mlen();
          undo(mark);
          if(val>bestVal || (val==bestVal && (rnd()&3)==0)){ bestVal=val; bestSide=s; bestU=cs[i]; }
        }
      }
      addv(bestU,bestSide); opS[nops]=bestSide; opV[nops]=bestU; nops++;
    }
    if(mlen()>bestlen){ setbest(); save(out); }
  }
  fprintf(stderr,"best=%d runs=%lld\n",bestlen,runs);
  return 0;
}
