#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define NV (NX*NY*NZ)

static int nbr[NV][6];
static int inS[NV];
static int nS[NV];
static int viol;
static int sizeS;
static int E;
static int bestS[NV]; static int bestSize=NV+1;
static double tlimit;

static inline int vid(int x,int y,int z){return (x*NY+y)*NZ+z;}

static unsigned long rs=88172645463325252UL;
static inline unsigned long xrnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double urand(void){ return (xrnd()>>11)*(1.0/9007199254740992.0); }
static inline int rnd(int n){ return (int)(xrnd()%(unsigned long)n); }

static void build(void){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=vid(x,y,z),k=0;
    nbr[v][k++]=vid((x+1)%NX,y,z);
    nbr[v][k++]=vid((x+NX-1)%NX,y,z);
    nbr[v][k++]=vid(x,(y+1)%NY,z);
    nbr[v][k++]=vid(x,(y+NY-1)%NY,z);
    nbr[v][k++]=vid(x,y,(z+1)%NZ);
    nbr[v][k++]=vid(x,y,(z+NZ-1)%NZ);
  }
}
static void recompute(void){
  memset(nS,0,sizeof(nS)); sizeS=0; E=0;
  for(int v=0;v<NV;v++) if(inS[v]) sizeS++;
  for(int v=0;v<NV;v++) if(inS[v]) for(int i=0;i<6;i++) nS[nbr[v][i]]++;
  for(int v=0;v<NV;v++) if(!inS[v]) for(int i=0;i<6;i++){int w=nbr[v][i]; if(!inS[w]&&w>v) E++;}
  viol=0;
  for(int v=0;v<NV;v++) if(!inS[v] && nS[v]<4) viol++;
}
static int mcount(void){ return NV-sizeS; }
static int pen(void){ int p=mcount()-E-1; return p<0?-p:p; }
static int cost(void){ return sizeS + 40*viol + 8*pen(); }

static void toggle(int v){
  int d = inS[v]? -1 : 1;
  if(inS[v]){ if(nS[v]<4) viol++; }
  else { if(nS[v]<4) viol--; }
  if(d==1){ for(int i=0;i<6;i++){int w=nbr[v][i]; if(!inS[w]) E--;} }
  else { for(int i=0;i<6;i++){int w=nbr[v][i]; if(!inS[w]) E++;} }
  inS[v]^=1; sizeS+=d;
  for(int i=0;i<6;i++){
    int u=nbr[v][i];
    int was=(nS[u]<4 && !inS[u]);
    nS[u]+=d;
    int now=(nS[u]<4 && !inS[u]);
    if(was!=now) viol += was? -1:1;
  }
}
static void save_best(void){
  FILE*f=fopen("/work/cbest.txt","w");
  for(int v=0;v<NV;v++) if(!bestS[v]) fprintf(f,"%d %d %d\n",v/(NY*NZ),(v/NZ)%NY,v%NZ);
  fclose(f);
  f=fopen("/work/cbestlen.txt","w"); fprintf(f,"%d\n",NV-bestSize); fclose(f);
}
/* full check: single path? */
static int is_single_path(void){
  int start=-1,cntP=0;
  for(int v=0;v<NV;v++) if(!inS[v]){cntP++; if(start<0)start=v;}
  if(cntP==0) return 0;
  static int seen[NV]; memset(seen,0,sizeof(seen));
  int stack[NV],sp=0; stack[sp++]=start; seen[start]=1; int reached=0;
  while(sp){int u=stack[--sp]; reached++;
    for(int i=0;i<6;i++){int w=nbr[u][i]; if(!inS[w]&&!seen[w]){seen[w]=1;stack[sp++]=w;}}}
  return reached==cntP;
}
static double now(void){ return (double)clock()/CLOCKS_PER_SEC; }

int main(int argc,char**argv){
  build();
  tlimit=argc>1?atof(argv[1]):10.0;
  if(argc>2) rs=strtoul(argv[2],0,10)*2654435761UL+12345;
  double t0=now(); long iters=0;
  while(now()-t0<tlimit){
    for(int v=0;v<NV;v++) inS[v]=(urand()<0.5);
    recompute();
    for(int pass=0;pass<2;pass++) for(int v=0;v<NV;v++) if(inS[v]){ toggle(v); if(viol>0||pen()>0) toggle(v); }
    double T0=3.0,T1=0.05;
    long maxit=1500000;
    for(long it=0;it<maxit;it++){
      double T=T0*pow(T1/T0,(double)it/(double)maxit);
      int v;
      if(viol>0 && urand()<0.6){
        int tries=0; v=rnd(NV);
        while(tries<300 && !(!inS[v]&&nS[v]<4)){ v=rnd(NV); tries++; }
        int cand[6],n=0;
        for(int i=0;i<6;i++){int w=nbr[v][i]; if(!inS[w]) cand[n++]=w;}
        if(n>0 && urand()<0.75) v=cand[rnd(n)];
      } else if(pen()>0 && urand()<0.4){
        /* try to reduce components: add a vertex that is adjacent to a P-vertex and outside */
        v=rnd(NV);
        int tries=0;
        while(tries<300 && !( !inS[v] && nS[v]==0 )){ v=rnd(NV); tries++; }
        if(tries>=300) v=rnd(NV);
        else { int cand[6],n=0;
          for(int i=0;i<6;i++){int w=nbr[v][i]; if(!inS[w]&&nS[w]>0) cand[n++]=w;}
          if(n>0) v=cand[rnd(n)];
        }
      } else v=rnd(NV);
      int c0=cost(); toggle(v); int c1=cost();
      if(!(c1<=c0||urand()<exp(-(c1-c0)/T))) toggle(v);
      iters++;
      if(viol==0&&pen()==0&&sizeS<bestSize){
        if(is_single_path()){ bestSize=sizeS; memcpy(bestS,inS,sizeof(inS)); save_best();
          fprintf(stderr,"[%6.2f] PATH m=%d\n",now()-t0,NV-bestSize); }
      }
      if((it&16383)==0 && now()-t0>tlimit) break;
    }
  }
  fprintf(stderr,"done best=%d iters=%ld\n",NV-bestSize,iters);
  return 0;
}
