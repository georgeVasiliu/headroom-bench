#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <time.h>
#define N 23
#define V (N*N)
#define MAXT 40000
#define MAXD 600
int Tn; int tri[MAXT][3]; int deg[V]; int tbv[V][MAXD];
unsigned char sel[V]; unsigned char tc[MAXT];
int S,C; int bestS; unsigned char bestSel[V];
const char*outfile="/work/anneal_best.txt";
uint64_t rs=88172645463325252ULL;
static inline uint64_t xr(){uint64_t x=rs;x^=x<<13;x^=x>>7;x^=x<<17;rs=x;return x;}
static inline int rnd(int n){return (int)(xr()%(uint64_t)n);}
static inline double rndd(){return (xr()>>11)*(1.0/9007199254740992.0);}
static inline int vid(int x,int y){return x*N+y;}
void add_tri(int a,int b,int c){tri[Tn][0]=a;tri[Tn][1]=b;tri[Tn][2]=c;tbv[a][deg[a]++]=Tn;tbv[b][deg[b]++]=Tn;tbv[c][deg[c]++]=Tn;Tn++;}
void gen(){Tn=0;for(int x=0;x<N;x++)for(int y=0;y<N;y++){int m=vid(x,y);for(int dx=-N+1;dx<N;dx++)for(int dy=-N+1;dy<N;dy++){if(dx==0&&dy==0)continue;if(!(dx>0||(dx==0&&dy>0)))continue;int ax=x-dx,ay=y-dy,cx=x+dx,cy=y+dy;if(ax>=0&&ax<N&&ay>=0&&ay<N&&cx>=0&&cx<N&&cy>=0&&cy<N)add_tri(vid(ax,ay),m,vid(cx,cy));}}}
void compute(){memset(tc,0,Tn);S=0;C=0;for(int v=0;v<V;v++)if(sel[v]){S++;for(int k=0;k<deg[v];k++)tc[tbv[v][k]]++;}for(int t=0;t<Tn;t++)if(tc[t]==3)C++;}
void save(){FILE*f=fopen(outfile,"w");for(int v=0;v<V;v++)if(bestSel[v])fprintf(f,"%d %d\n",v/N,v%N);fclose(f);}
void set_best(){bestS=S;memcpy(bestSel,sel,V);save();printf("best %d\n",bestS);fflush(stdout);}
int main(int argc,char**argv){
 int seconds=argc>1?atoi(argv[1]):20;
 if(argc>2)rs=strtoull(argv[2],0,10);
 gen(); bestS=0; memset(bestSel,0,V);
 time_t t0=time(0);
 // initialize random density
 double dens=0.20;
 for(int v=0;v<V;v++)sel[v]=(rndd()<dens);
 compute();
 double lambda=2.5;
 double T=1.2;
 long it=0;
 double Tmin=0.03, Tmax=1.2;
 int cycle=2000000;
 while(time(0)-t0<seconds){
   it++;
   // choose vertex: if C>0 sometimes choose a conflict triple vertex
   int v;
   if(C>0 && rnd(100)<80){
      // find random conflicting triple (linear scan expensive); maintain list? For now sample vertex from random triple with tc==3 via rejection
      int t; int tries=0;
      do{t=rnd(Tn);tries++;}while(tc[t]!=3 && tries<1000);
      if(tc[t]==3){v=tri[t][rnd(3)];}
      else v=rnd(V);
   } else v=rnd(V);
   int add = !sel[v];
   int dC=0;
   if(add){
      for(int k=0;k<deg[v];k++) if(tc[tbv[v][k]]==2) dC++;
   } else {
      for(int k=0;k<deg[v];k++) if(tc[tbv[v][k]]==3) dC--;
   }
   int dS = add?1:-1;
   double dF = dS - lambda*dC;
   int accept = dF>=0;
   if(!accept){ if(rndd() < exp(dF/T)) accept=1; }
   if(accept){
      if(add){sel[v]=1;S++;for(int k=0;k<deg[v];k++){int t=tbv[v][k];if(tc[t]==2)C++;tc[t]++;}}
      else {sel[v]=0;S--;for(int k=0;k<deg[v];k++){int t=tbv[v][k];if(tc[t]==3)C--;tc[t]--;}}
   }
   if(C==0 && S>bestS) set_best();
   // cooling with reheats
   T *= 0.999999;
   if(T<Tmin){T=Tmax;}
   if((it%1000000)==0){ lambda = 2.0 + 1.5*rndd(); }
 }
 printf("done it=%ld best=%d C=%d S=%d\n",it,bestS,C,S);
 return 0;
}
