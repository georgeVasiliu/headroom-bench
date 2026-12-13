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
int cnt[MAXE];
// violated edges list
int viol[MAXE]; int violpos[MAXE]; int nviol=0;
void addviol(int e){ if(violpos[e]<0){ violpos[e]=nviol; viol[nviol++]=e; } }
void delviol(int e){ int p=violpos[e]; if(p<0)return; violpos[e]=-1; nviol--; int last=viol[nviol]; viol[p]=last; violpos[last]=p; }
int main(int argc,char**argv){
  FILE*f=fopen("edges.txt","r"); fscanf(f,"%d %d",&V,&E);
  for(int i=0;i<E;i++) fscanf(f,"%d %d %d",&edge[i][0],&edge[i][1],&edge[i][2]);
  fclose(f);
  for(int v=0;v<V;v++){ adj[v]=malloc(sizeof(int)*64); adjsz[v]=0; }
  // count degrees
  int deg[MAXV]={0};
  for(int i=0;i<E;i++) for(int k=0;k<3;k++) deg[edge[i][k]]++;
  for(int v=0;v<V;v++){ adj[v]=malloc(sizeof(int)*(deg[v]+1)); adjsz[v]=0; }
  for(int i=0;i<E;i++) for(int k=0;k<3;k++){ int v=edge[i][k]; adj[v][adjsz[v]++]=i; }
  rs = argc>1? strtoull(argv[1],0,10) : 12345;
  double maxt = argc>2? atof(argv[2]) : 20.0;
  clock_t t0=clock();
  // init: random greedy
  int order[MAXV];
  for(int it=0; it<1000000; it++){
    for(int v=0;v<V;v++) order[v]=v;
    for(int i=V-1;i>0;i--){int j=rnd(i+1); int tmp=order[i];order[i]=order[j];order[j]=tmp;}
    for(int v=0;v<V;v++) inS[v]=0;
    for(int i=0;i<E;i++){cnt[i]=0;violpos[i]=-1;} nviol=0;
    int sz=0;
    for(int oi=0;oi<V;oi++){
      int v=order[oi]; int bad=0;
      for(int k=0;k<adjsz[v];k++){int e=adj[v][k]; if(cnt[e]>=2){bad=1;break;}}
      if(!bad){ inS[v]=1; sz++; for(int k=0;k<adjsz[v];k++){int e=adj[v][k]; if(++cnt[e]==3) addviol(e);} }
    }
    if(sz>bestSize){bestSize=sz; for(int v=0;v<V;v++) bestSet[v]=inS[v];
      printf("init greedy %d  t=%.1f\n",sz,(double)(clock()-t0)/CLOCKS_PER_SEC); fflush(stdout);}
    if((double)(clock()-t0)/CLOCKS_PER_SEC>maxt*0.5) break;
  }
  // save best so far
  FILE*g=fopen("best.txt","w"); for(int v=0;v<V;v++) if(bestSet[v]) fprintf(g,"%d %d\n",v/23,v%23); fclose(g);
  printf("best=%d\n",bestSize);
  return 0;
}
