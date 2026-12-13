#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define MAXV 600
#define MAXE 40000
int V,E;
int edge[MAXE][3];
int *adj[MAXV]; int adjsz[MAXV];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rnd(int n){return (int)(xr()%(unsigned)n);}
int inS[MAXV];
int bestSize=0; int bestSet[MAXV];
int cnt[MAXE]; double w[MAXE];
int viol[MAXE]; int violpos[MAXE]; int nviol=0;
void addviol(int e){ violpos[e]=nviol; viol[nviol++]=e; }
void delviol(int e){ int p=violpos[e]; violpos[e]=-1; nviol--; int last=viol[nviol]; viol[p]=last; violpos[last]=p; }
void savebest(){
  FILE*g=fopen("best.txt","w"); for(int v=0;v<V;v++) if(bestSet[v]) fprintf(g,"%d %d\n",v/23,v%23); fclose(g);
}
clock_t t0;
double elapsed(){return (double)(clock()-t0)/CLOCKS_PER_SEC;}
int main(int argc,char**argv){
  FILE*f=fopen("edges.txt","r"); if(fscanf(f,"%d %d",&V,&E)!=2)return 1;
  for(int i=0;i<E;i++) if(fscanf(f,"%d %d %d",&edge[i][0],&edge[i][1],&edge[i][2])!=3)return 1;
  fclose(f);
  int deg[MAXV]; memset(deg,0,sizeof deg);
  for(int i=0;i<E;i++) for(int k=0;k<3;k++) deg[edge[i][k]]++;
  for(int v=0;v<V;v++){ adj[v]=malloc(sizeof(int)*(deg[v]+1)); adjsz[v]=0; }
  for(int i=0;i<E;i++) for(int k=0;k<3;k++){ int v=edge[i][k]; adj[v][adjsz[v]++]=i; }
  rs = argc>1? strtoull(argv[1],0,10) : 12345;
  double maxt = argc>2? atof(argv[2]) : 20.0;
  t0=clock();
  for(int i=0;i<E;i++) w[i]=1.0;
  for(int v=0;v<V;v++) inS[v]=0;
  for(int i=0;i<E;i++){cnt[i]=0;violpos[i]=-1;} nviol=0;
  int sz=0;
  long long step=0, lastImp=0;
  int tabu[MAXV]; memset(tabu,0,sizeof tabu);
  while(elapsed()<maxt){
    step++;
    if(nviol==0){
      if(sz>bestSize){ bestSize=sz; for(int v=0;v<V;v++) bestSet[v]=inS[v]; printf("best %d at step %lld t=%.1f\n",sz,step,elapsed()); fflush(stdout); savebest(); lastImp=step;}
      if(sz==V) break;
      // add lowest-loss non-S vertex
      double bl=1e18; int cand=0,nc=0;
      for(int v=0;v<V;v++) if(!inS[v]){
        double loss=0;
        for(int k=0;k<adjsz[v];k++){int e=adj[v][k]; if(cnt[e]==2) loss+=w[e];}
        if(loss<bl-1e-12){bl=loss;cand=v;nc=1;} else if(loss<bl+1e-12){ nc++; if(rnd(nc)==0) cand=v; }
      }
      (void)nc;
      // force add
      inS[cand]=1; sz++; tabu[cand]=step;
      for(int k=0;k<adjsz[cand];k++){int e=adj[cand][k]; cnt[e]++; if(cnt[e]==3) addviol(e);}
    } else {
      int e = viol[rnd(nviol)];
      // sometimes pick max weight
      if(rnd(4)==0){ double bw=-1; for(int j=0;j<nviol;j++){int ee=viol[j]; if(w[ee]>bw){bw=w[ee];e=ee;}} }
      w[e]+=1.0;
      // choose vertex in e&inS maximizing dscore, avoid tabu recent
      int bv=-1; double bs=-1e18; int nc2=0;
      for(int k=0;k<3;k++){
        int v=edge[e][k]; if(!inS[v])continue;
        double sc=0;
        for(int j=0;j<adjsz[v];j++){int ee=adj[v][j]; if(cnt[ee]==3) sc+=w[ee]; else if(cnt[ee]==2) sc-=w[ee];}
        if(step-tabu[v]<3) sc-=1e6; // tabu
        if(sc>bs+1e-12){bs=sc;bv=v;nc2=1;} else if(sc>bs-1e-12){nc2++; if(rnd(nc2)==0)bv=v;}
      }
      if(bv<0) bv=edge[e][0];
      inS[bv]=0; sz--;
      for(int k=0;k<adjsz[bv];k++){int ee=adj[bv][k]; if(cnt[ee]==3) delviol(ee); cnt[ee]--;}
    }
    if(step-lastImp> 3000000){ // restart-ish: reset weights
      for(int i=0;i<E;i++) w[i]=1.0;
      lastImp=step;
    }
  }
  printf("FINAL best=%d steps=%lld\n",bestSize,step);
  savebest();
  return 0;
}
