#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
static int NX,NY,NZ,N;
static int (*nbr)[6]; static int deg[600];
static int P[1200], pos[600];
static int bestP[1200], bestL=0;
static int L=0;
static unsigned long long rng;
static const char* outfn;
static inline unsigned long long xr(void){ rng^=rng<<13; rng^=rng>>7; rng^=rng<<17; return rng; }
static inline int rnd(int n){ return (int)(xr()%(unsigned long long)n); }
static inline int idx(int x,int y,int z){ return (x*NY+y)*NZ+z; }
static void addn(int v,int w){ if(w==v) return; for(int k=0;k<deg[v];k++) if(nbr[v][k]==w) return; nbr[v][deg[v]++]=w; }
static void build(void){
  N=NX*NY*NZ; nbr=malloc(sizeof(int)*6*N);
  for(int v=0;v<N;v++) deg[v]=0;
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=idx(x,y,z);
    addn(v,idx((x+1)%NX,y,z)); addn(v,idx((x+NX-1)%NX,y,z));
    if(NY>1){ addn(v,idx(x,(y+1)%NY,z)); addn(v,idx(x,(y+NY-1)%NY,z)); }
    if(NZ>1){ addn(v,idx(x,y,(z+1)%NZ)); addn(v,idx(x,y,(z+NZ-1)%NZ)); }
  }
}
static void savebest(void){
  FILE*f=fopen(outfn,"w");
  for(int i=0;i<bestL;i++){ int v=bestP[i]; int z=v%NZ,t=v/NZ,y=t%NY,x=t/NY; fprintf(f,"%d %d %d\n",x,y,z);}
  fclose(f);
}
static void setbest(void){ if(L>bestL){ bestL=L; memcpy(bestP,P,sizeof(int)*L); savebest(); } }
static int tail_move(void){
  int v=P[L-1]; int cand[6],nc=0;
  for(int k=0;k<deg[v];k++){ int w=nbr[v][k]; if(pos[w]<0) cand[nc++]=w; }
  if(!nc) return 0;
  int x=cand[rnd(nc)]; int best=-1;
  for(int k=0;k<deg[x];k++){ int w=nbr[x][k]; int p=pos[w]; if(p>=0&&p<L-1&&p>best) best=p; }
  for(int k=0;k<=best;k++) pos[P[k]]=-1;
  int nl=L-best;
  for(int k=0;k<nl-1;k++){ int q=P[best+1+k]; P[k]=q; pos[q]=k; }
  P[nl-1]=x; pos[x]=nl-1; L=nl; return 1;
}
static int head_move(void){
  int v=P[0]; int cand[6],nc=0;
  for(int k=0;k<deg[v];k++){ int w=nbr[v][k]; if(pos[w]<0) cand[nc++]=w; }
  if(!nc) return 0;
  int x=cand[rnd(nc)]; int mn=L;
  for(int k=0;k<deg[x];k++){ int w=nbr[x][k]; int p=pos[w]; if(p>0&&p<mn) mn=p; }
  for(int k=mn;k<L;k++) pos[P[k]]=-1;
  for(int k=mn-1;k>=0;k--){ int q=P[k]; P[k+1]=q; pos[q]=k+1; }
  P[0]=x; pos[x]=0; L=mn+1; return 1;
}
static int greedy_extend(void){
  int grew=0,again=1;
  while(again){ again=0;
    int v=P[L-1];
    for(int k=0;k<deg[v];k++){ int w=nbr[v][k]; if(pos[w]>=0) continue; int ok=1;
      for(int j=0;j<deg[w];j++){ int u=nbr[w][j]; if(u!=v&&pos[u]>=0){ok=0;break;} }
      if(ok){ P[L]=w; pos[w]=L; L++; grew=1; again=1; break; } }
    if(again) continue;
    v=P[0];
    for(int k=0;k<deg[v];k++){ int w=nbr[v][k]; if(pos[w]>=0) continue; int ok=1;
      for(int j=0;j<deg[w];j++){ int u=nbr[w][j]; if(u!=v&&pos[u]>=0){ok=0;break;} }
      if(ok){ for(int k2=L-1;k2>=0;k2--){ int q=P[k2]; P[k2+1]=q; pos[q]=k2+1; } P[0]=w; pos[w]=0; L++; grew=1; again=1; break; } }
  }
  return grew;
}
static void reverse_path(void){ for(int i=0;i<L/2;i++){int a=P[i],b=P[L-1-i];P[i]=b;P[L-1-i]=a;} for(int i=0;i<L;i++)pos[P[i]]=i; }
static void setpath_from_best(void){ memset(pos,-1,sizeof(int)*N); memcpy(P,bestP,sizeof(int)*bestL); L=bestL; for(int i=0;i<L;i++)pos[P[i]]=i; }
static void random_start(void){ memset(pos,-1,sizeof(int)*N); int v=rnd(N); P[0]=v; pos[v]=0; L=1; greedy_extend(); }
int main(int argc,char**argv){
  NX=atoi(argv[1]);NY=atoi(argv[2]);NZ=atoi(argv[3]);
  double tlimit=atof(argv[4]); rng=strtoull(argv[5],0,10); if(!rng)rng=1;
  outfn=argv[6]; int restartthresh=argc>7?atoi(argv[7]):20000;
  build(); memset(pos,-1,sizeof(int)*N);
  clock_t t0=clock(); long long moves=0; long long since=0;
  random_start();
  while(1){
    if((moves&65535)==0){ if((double)(clock()-t0)/CLOCKS_PER_SEC>tlimit) break; }
    int r=rnd(100);
    if(r<45) tail_move(); else if(r<90) head_move(); else reverse_path();
    moves++; since++;
    if(L>bestL){ setbest(); greedy_extend(); if(L>bestL) setbest(); since=0; }
    if(since>restartthresh){ since=0; if(bestL>0&&rnd(100)<85){ setpath_from_best(); if(rnd(4)==0){int k=1+rnd(50); for(int i=0;i<k;i++){ if(rnd(2))tail_move(); else head_move(); } } } else random_start(); }
  }
  printf("%dx%dx%d N=%d best=%d\n",NX,NY,NZ,N,bestL);
  savebest(); return 0;
}
