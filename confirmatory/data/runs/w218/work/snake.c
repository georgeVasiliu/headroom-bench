#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)
#define MAXOP (4*N+16)

static int nbr[N][6];
static int inP[N], cnt[N];
static int buf[2*N], h, t;
static int bestPath[N], bestL = 0;
static unsigned long long rs;
static double PMIN = 0.85;
static const char *outfile = "/work/best.txt";

static int opT[MAXOP], opV[MAXOP], nops;

static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int n){ return (int)(rnd()%(unsigned long long)n); }
static inline double rndd(void){ return (double)(rnd()>>11)/9007199254740992.0; }

static int vid(int x,int y,int z){ return (x*NY+y)*NZ+z; }

static void build(void){
  int x,y,z,k;
  for(x=0;x<NX;x++)for(y=0;y<NY;y++)for(z=0;z<NZ;z++){
    int v=vid(x,y,z); k=0;
    nbr[v][k++]=vid((x+1)%NX,y,z);
    nbr[v][k++]=vid((x+NX-1)%NX,y,z);
    nbr[v][k++]=vid(x,(y+1)%NY,z);
    nbr[v][k++]=vid(x,(y+NY-1)%NY,z);
    nbr[v][k++]=vid(x,y,(z+1)%NZ);
    nbr[v][k++]=vid(x,y,(z+NZ-1)%NZ);
  }
}
static inline void addv(int v){ inP[v]=1; for(int i=0;i<6;i++) cnt[nbr[v][i]]++; }
static inline void remv(int v){ inP[v]=0; for(int i=0;i<6;i++) cnt[nbr[v][i]]--; }

static inline int onward(int u){
  int s=0;
  for(int j=0;j<6;j++){ int w=nbr[u][j]; if(!inP[w]&&cnt[w]==0) s++; }
  return s;
}

static void grow(void){
  for(;;){
    int hcand[6], tcand[6], hc=0, tc=0;
    int e=buf[h];
    for(int i=0;i<6;i++){int u=nbr[e][i]; if(!inP[u]&&cnt[u]==1) hcand[hc++]=u;}
    e=buf[t];
    for(int i=0;i<6;i++){int u=nbr[e][i]; if(!inP[u]&&cnt[u]==1) tcand[tc++]=u;}
    if(!hc&&!tc) return;
    int useHead;
    if(!hc) useHead=0; else if(!tc) useHead=1;
    else if(hc<tc) useHead=1; else if(tc<hc) useHead=0; else useHead=rndint(2);
    int *cand = useHead?hcand:tcand; int nc = useHead?hc:tc;
    int pick;
    if(nc>1 && rndd()>PMIN) pick=rndint(nc);
    else {
      int bs=1000,bn=0,bidx[6];
      for(int i=0;i<nc;i++){
        int s=onward(cand[i]);
        if(s<bs){bs=s;bidx[0]=i;bn=1;} else if(s==bs){bidx[bn++]=i;}
      }
      pick=bidx[rndint(bn)];
    }
    int u=cand[pick];
    if(useHead){ buf[--h]=u; opT[nops]=0; opV[nops++]=u; }
    else { buf[++t]=u; opT[nops]=1; opV[nops++]=u; }
    addv(u);
  }
}

static void savebest(void){
  FILE *f=fopen(outfile,"w");
  for(int i=h;i<=t;i++){
    int v=buf[i];
    int z=v%NZ; int y=(v/NZ)%NY; int x=v/(NZ*NY);
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
}

int main(int argc,char**argv){
  build();
  double tl = argc>1?atof(argv[1]):30.0;
  unsigned long long seed = argc>2?strtoull(argv[2],0,10):12345;
  if(argc>3) outfile=argv[3];
  rs = seed*0x9E3779B97F4A7C15ULL + 0x1234567ULL;
  if(!rs) rs=1;
  clock_t t0=clock();
  long long iters=0, improves=0;

  while((double)(clock()-t0)/CLOCKS_PER_SEC < tl){
    // fresh start
    memset(inP,0,sizeof inP); memset(cnt,0,sizeof cnt);
    h=t=N; nops=0;
    int v=rndint(N);
    buf[N]=v; addv(v);
    PMIN=0.85;
    grow();
    int curL=t-h+1;
    if(curL>bestL){ bestL=curL; memcpy(bestPath,buf+h,sizeof(int)*curL); savebest(); improves++; }
    long long stall=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tl && stall < 60000){
      iters++;
      int L=t-h+1;
      if(L<3) break;
      int maxk=L-2;
      int lim = (rndd()<0.7)?20:80;
      if(lim>maxk) lim=maxk;
      int k=1+rndint(lim);
      PMIN = 0.45+0.55*rndd();
      nops=0;
      int fromTail=rndint(2);
      for(int i=0;i<k;i++){
        if(t-h+1<=1) break;
        if(fromTail){ int u=buf[t]; remv(u); t--; opT[nops]=3; opV[nops++]=u; }
        else { int u=buf[h]; remv(u); h++; opT[nops]=2; opV[nops++]=u; }
      }
      grow();
      int newL=t-h+1;
      if(newL>bestL){ bestL=newL; memcpy(bestPath,buf+h,sizeof(int)*newL); savebest(); improves++; stall=0; }
      else stall++;
      if(newL>=L){ /* accept */ }
      else {
        // revert
        for(int i=nops-1;i>=0;i--){
          int typ=opT[i], u=opV[i];
          if(typ==0){ /* was add head */ int w=buf[h]; remv(w); h++; }
          else if(typ==1){ int w=buf[t]; remv(w); t--; }
          else if(typ==2){ buf[--h]=u; addv(u); }
          else { buf[++t]=u; addv(u); }
        }
      }
    }
  }
  fprintf(stderr,"best=%d improves=%lld iters=%lld\n",bestL,improves,iters);
  // rewrite best
  {
    FILE *f=fopen(outfile,"w");
    for(int i=0;i<bestL;i++){
      int v=bestPath[i];
      int z=v%NZ; int y=(v/NZ)%NY; int x=v/(NZ*NY);
      fprintf(f,"%d %d %d\n",x,y,z);
    }
    fclose(f);
  }
  return 0;
}
