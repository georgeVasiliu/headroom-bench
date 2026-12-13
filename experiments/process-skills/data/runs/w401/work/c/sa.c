#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <time.h>
#define N 504
#include "adj.h"
char x[N]; int d[N];
int bestE=1000000; char bx[N];
static inline int sc(int v){ int dv=d[v]; if(x[v]) return dv==2?-1:(dv==1?0:(dv==0?2:dv)); return 3*dv; }
static inline uint64_t rnd(){ static uint64_t s=88172645463325252ULL; s^=s<<13;s^=s>>7;s^=s<<17;return s; }
static int comp[N],order[N];
static void extract(){
  // find longest path/cycle component in bx
  static char seen[N]; memset(seen,0,N);
  int bl=0; static int bestp[N]; 
  for(int s=0;s<N;s++){
    if(!bx[s]||seen[s]) continue;
    // bfs component
    int q[N],h=0,t=0; q[t++]=s; seen[s]=1;
    while(h<t){int v=q[h++];for(int k=0;k<6;k++){int u=ADJ[v][k]; if(bx[u]&&!seen[u]){seen[u]=1;q[t++]=u;}}}
    // degrees within
    int bad=0; for(int i=0;i<t;i++){int v=q[i],dg=0; for(int k=0;k<6;k++) if(bx[ADJ[v][k]]) dg++; if(dg==0||dg>2) bad=1;}
    if(bad) continue;
    // traverse
    int start=-1; for(int i=0;i<t;i++){int v=q[i],dg=0; for(int k=0;k<6;k++) if(bx[ADJ[v][k]]) dg++; if(dg<=1) start=v;}
    int len=0; static int pth[N];
    if(start>=0){
      int prev=-1,cur=start;
      while(cur>=0){ pth[len++]=cur; int nx=-1; for(int k=0;k<6;k++){int u=ADJ[cur][k]; if(bx[u]&&u!=prev){nx=u;break;}} prev=cur;cur=nx; if(len>t+1)break; }
    } else {
      // cycle: start anywhere, walk until back
      int cur=s,prev=-1;
      while(1){ pth[len++]=cur; int nx=-1; for(int k=0;k<6;k++){int u=ADJ[cur][k]; if(bx[u]&&u!=prev){nx=u;break;}} if(nx==s) break; prev=cur;cur=nx; if(len>t+1)break; }
    }
    if(len>bl){bl=len; memcpy(bestp,pth,len*sizeof(int));}
  }
  if(bl>0){ FILE*f=fopen("best.txt","w"); for(int i=0;i<bl;i++){int v=bestp[i];fprintf(f,"%d %d %d\n",v%7,(v/7)%8,v/56);} fclose(f); fprintf(stderr,"saved %d\n",bl);}
}
int main(int argc,char**argv){
  double tl=argc>1?atof(argv[1]):60; 
  if(argc>2) { uint64_t s=atoll(argv[2]); for(int i=0;i<5;i++){rnd();} }
  clock_t t0=clock();
  int restart=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tl){
    restart++;
    memset(x,0,N); memset(d,0,N);
    for(int v=0;v<N;v++) if(rnd()%100<60){ x[v]=1; for(int k=0;k<6;k++) d[ADJ[v][k]]++; }
    long E=0; for(int v=0;v<N;v++) E+=sc(v);
    long it=0; double T=2.0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC<tl){
      it++;
      if((it&0x3FFF)==0){ T*=0.99; if(T<0.05)T=0.05;
        if((double)(clock()-t0)/CLOCKS_PER_SEC>tl) break; }
      int v=rnd()%N;
      long old=sc(v); int ou[6];
      for(int k=0;k<6;k++){ou[k]=sc(ADJ[v][k]);}
      // flip
      x[v]^=1; int dl=x[v]?1:-1;
      for(int k=0;k<6;k++) d[ADJ[v][k]]+=dl;
      long nw=sc(v); for(int k=0;k<6;k++) nw+=sc(ADJ[v][k]);
      long delta=nw-(old+({long s2=0;for(int k=0;k<6;k++)s2+=ou[k];s2;}));
      if(delta<=0 || (rnd()%1000000)/1000000.0 < exp(-delta/T)){
        E+=delta;
        if(E<bestE){bestE=E; memcpy(bx,x,N);}
      } else {
        x[v]^=1; int dl2=-dl; for(int k=0;k<6;k++) d[ADJ[v][k]]+=dl2;
      }
      if(bestE<=-295) break;
    }
    if(bestE<=-295) break;
  }
  fprintf(stderr,"restarts %d bestE %ld\n",restart,bestE);
  extract();
  return 0;
}
