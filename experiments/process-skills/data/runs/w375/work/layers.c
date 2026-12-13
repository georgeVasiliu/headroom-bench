#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

/* 3D torus 7x8x9. Construction: slice by y (8 layers). Each layer is an induced
   path (snake) in the plane C7xC9 over coords (x,z). Layer y+1 may only use
   positions not used by layer y, plus the crossing point. Layer 7 must also
   avoid layer 0 (y-wrap). */

#define P 63
static int pnbr[P][4];
static int pallowed[P], pin[P], pcnt[P], ppath[P], plen;
static int bestlay[P], bestlaylen;
static int dfscount, dfsbudget, depthcap, needfree=1;
static int endmask[P];

static unsigned long long rs;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int n){ return (int)(xr()%(unsigned)n); }
static inline int pidx(int x,int z){ return x*9+z; }

static void buildplane(void){
  for(int x=0;x<7;x++)for(int z=0;z<9;z++){
    int p=pidx(x,z);
    pnbr[p][0]=pidx((x+1)%7,z);
    pnbr[p][1]=pidx((x+6)%7,z);
    pnbr[p][2]=pidx(x,(z+1)%9);
    pnbr[p][3]=pidx(x,(z+8)%9);
  }
}
static inline void padd(int v){ pin[v]=1; ppath[plen++]=v; for(int i=0;i<4;i++) pcnt[pnbr[v][i]]++; }
static inline void prem(void){ int v=ppath[--plen]; pin[v]=0; for(int i=0;i<4;i++) pcnt[pnbr[v][i]]--; }

static void pdfs(void){
  int c[4],nc=0;
  for(int i=0;i<4;i++){ int u=pnbr[ppath[plen-1]][i]; if(pallowed[u]&&!pin[u]&&pcnt[u]==1) c[nc++]=u; }
  int nce=0; for(int i=0;i<nc;i++) if(endmask[c[i]]) nce++;
  if((nce>0||!needfree) && plen>bestlaylen){ bestlaylen=plen; memcpy(bestlay,ppath,sizeof(int)*plen); }
  if(plen>=depthcap) return;
  if(++dfscount>=dfsbudget) return;
  for(int i=nc-1;i>0;i--){ int j=rnd(i+1); int t=c[i];c[i]=c[j];c[j]=t; }
  for(int i=0;i<nc;i++){
    padd(c[i]); pdfs(); prem();
    if(dfscount>=dfsbudget) return;
    if(plen>=depthcap) return;
  }
}

/* build a layer snake: allowed mask, entry position, cap on length */
static int buildlayer(int entry,int cap,int budget){
  plen=0; memset(pin,0,sizeof pin); memset(pcnt,0,sizeof pcnt);
  bestlaylen=0; dfscount=0; dfsbudget=budget; depthcap=cap;
  padd(entry); pdfs();
  return bestlaylen;
}

static int S[8][P];      /* layer supports */
static int laypath[8][P], laylen[8];
static int besttotal, bestS[8][P], bestlaypath[8][P], bestlaylen2[8];

int main(int argc,char**argv){
  rs = argc>1? strtoull(argv[1],0,10)*2654435761ULL+12345 : 88172645463325252ULL;
  if(!rs) rs=12345;
  double tlimit = argc>2? atof(argv[2]) : 10.0;
  int cap = argc>3? atoi(argv[3]) : 31;
  int budget = argc>4? atoi(argv[4]) : 3000;
  buildplane();
  struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts);
  double t0=ts.tv_sec+1e-9*ts.tv_nsec;
  besttotal=0; long long tries=0;
  for(;;){
    clock_gettime(CLOCK_MONOTONIC,&ts);
    double t=ts.tv_sec+1e-9*ts.tv_nsec;
    if(t-t0>=tlimit) break;
    tries++;
    /* layer 0 */
    int entry=rnd(P);
    int used[P]; memset(used,0,sizeof used);
    int ok=1, total=0;
    for(int y=0;y<8;y++){
      memset(pallowed,1,sizeof pallowed);
      if(y>0){ for(int p=0;p<P;p++) if(S[y-1][p]) pallowed[p]=0; pallowed[entry]=1; }
      if(y==7){ for(int p=0;p<P;p++) if(S[0][p]) pallowed[p]=0; pallowed[entry]=1; }
      needfree = (y<7);
      for(int p=0;p<P;p++) endmask[p] = (y==6)? !S[0][p] : 1;
      int l=buildlayer(entry, y==7?63:cap, budget);
      if(l<2){ ok=0; fprintf(stderr,"fail y=%d l=%d entry=%d\n",y,l,entry); break; }
      laylen[y]=l; memcpy(laypath[y],bestlay,sizeof(int)*l);
      memset(S[y],0,sizeof S[y]);
      for(int i=0;i<l;i++){ S[y][laypath[y][i]]=1; used[laypath[y][i]]=1; }
      total+=l;
      entry=laypath[y][l-1];
    }
    if(!ok) continue;
    if(total>besttotal){
      besttotal=total;
      for(int y=0;y<8;y++){ bestlaylen2[y]=laylen[y]; memcpy(bestlaypath[y],laypath[y],sizeof(int)*laylen[y]); }
      fprintf(stderr,"total %d (",total);
      for(int y=0;y<8;y++) fprintf(stderr,"%d ",laylen[y]);
      fprintf(stderr,") tries %lld\n",tries);
      /* write candidate */
      FILE*f=fopen("/work/cand.txt","w");
      for(int y=0;y<8;y++) for(int i=0;i<laylen[y];i++){ int p=laypath[y][i]; fprintf(f,"%d %d %d\n",p/9,y,p%9); }
      fclose(f);
    }
  }
  printf("BEST %d tries %lld\n",besttotal,tries);
  return 0;
}
