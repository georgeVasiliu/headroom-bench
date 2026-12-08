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
int bestSize=-1; int bestSet[MAXV];
int cnt[MAXE]; double w[MAXE];
int viol[MAXE]; int violpos[MAXE]; int nviol=0;
void addviol(int e){ violpos[e]=nviol; viol[nviol++]=e; }
void delviol(int e){ int p=violpos[e]; violpos[e]=-1; nviol--; int last=viol[nviol]; viol[p]=last; violpos[last]=p; }
clock_t t0; double elapsed(){return (double)(clock()-t0)/CLOCKS_PER_SEC;}
void savebest(){FILE*g=fopen("best.txt","w");for(int v=0;v<V;v++)if(bestSet[v])fprintf(g,"%d %d\n",v/23,v%23);fclose(g);}
int main(int argc,char**argv){
  FILE*f=fopen("edges.txt","r"); if(fscanf(f,"%d %d",&V,&E)!=2)return 1;
  for(int i=0;i<E;i++) if(fscanf(f,"%d %d %d",&edge[i][0],&edge[i][1],&edge[i][2])!=3)return 1;
  fclose(f);
  int deg[MAXV]; memset(deg,0,sizeof deg);
  for(int i=0;i<E;i++) for(int k=0;k<3;k++) deg[edge[i][k]]++;
  for(int v=0;v<V;v++){ adj[v]=malloc(sizeof(int)*(deg[v]+1)); adjsz[v]=0; }
  for(int i=0;i<E;i++) for(int k=0;k<3;k++){ int v=edge[i][k]; adj[v][adjsz[v]++]=i; }
  rs=argc>1?strtoull(argv[1],0,10):12345;
  double maxt=argc>2?atof(argv[2]):20.0;
  t0=clock();
  // load existing best
  memset(bestSet,0,sizeof bestSet);
  FILE*g=fopen("best.txt","r"); int a,b,n0=0;
  if(g){ while(fscanf(g,"%d %d",&a,&b)==2){ bestSet[a*23+b]=1; n0++; } fclose(g); bestSize=n0; }
  printf("loaded %d\n",bestSize); fflush(stdout);
  while(elapsed()<maxt){
    // restart: random greedy from scratch
    for(int v=0;v<V;v++) inS[v]=0;
    for(int i=0;i<E;i++){cnt[i]=0;violpos[i]=-1;w[i]=1.0;} nviol=0;
    int order[MAXV]; for(int v=0;v<V;v++) order[v]=v;
    for(int i=V-1;i>0;i--){int j=rnd(i+1);int t=order[i];order[i]=order[j];order[j]=t;}
    int sz=0;
    for(int i=0;i<V;i++){int v=order[i]; int bad=0; for(int k=0;k<adjsz[v];k++){int e=adj[v][k]; if(cnt[e]>=2){bad=1;break;}}
      if(!bad){inS[v]=1;sz++;for(int k=0;k<adjsz[v];k++){int e=adj[v][k]; if(++cnt[e]==3)addviol(e);}}}
    if(sz>bestSize){bestSize=sz;for(int v=0;v<V;v++)bestSet[v]=inS[v];savebest();printf("best %d (greedy) t=%.1f\n",sz,elapsed());fflush(stdout);}
    long long step=0,lastImp=0; int tabu[MAXV]; memset(tabu,0,sizeof tabu);
    double phaseEnd=elapsed()+1.0+ (rnd(100)/100.0)*1.0;
    while(elapsed()<maxt && elapsed()<phaseEnd){
      step++;
      if(nviol==0){
        if(sz>bestSize){bestSize=sz;for(int v=0;v<V;v++)bestSet[v]=inS[v];savebest();printf("best %d step %lld t=%.1f\n",sz,step,elapsed());fflush(stdout);lastImp=step;}
        double bl=1e18;int cand=-1,nc=0;
        for(int v=0;v<V;v++) if(!inS[v]){ double loss=0;
          for(int k=0;k<adjsz[v];k++){int e=adj[v][k]; if(cnt[e]==2) loss+=w[e];}
          if(loss<bl-1e-12){bl=loss;cand=v;nc=1;} else if(loss<bl+1e-12){nc++; if(rnd(nc)==0)cand=v;}}
        if(cand<0) break;
        inS[cand]=1;sz++;tabu[cand]=step;
        for(int k=0;k<adjsz[cand];k++){int e=adj[cand][k]; if(++cnt[e]==3)addviol(e);}
      } else {
        int e=viol[rnd(nviol)];
        if(rnd(4)==0){double bw=-1;for(int j=0;j<nviol;j++){int ee=viol[j];if(w[ee]>bw){bw=w[ee];e=ee;}}}
        w[e]+=1.0;
        int bv=-1;double bs=-1e18;int nc2=0;
        for(int k=0;k<3;k++){int v=edge[e][k]; if(!inS[v])continue; double sc=0;
          for(int j=0;j<adjsz[v];j++){int ee=adj[v][j]; if(cnt[ee]==3)sc+=w[ee]; else if(cnt[ee]==2)sc-=w[ee];}
          if(step-tabu[v]<3) sc-=1e6;
          if(sc>bs+1e-12){bs=sc;bv=v;nc2=1;} else if(sc>bs-1e-12){nc2++;if(rnd(nc2)==0)bv=v;}}
        if(bv<0){bv=-1;for(int k=0;k<3;k++) if(inS[edge[e][k]]){bv=edge[e][k];break;} if(bv<0)bv=edge[e][0];}
        inS[bv]=0;sz--;
        for(int k=0;k<adjsz[bv];k++){int ee=adj[bv][k]; if(cnt[ee]==3)delviol(ee); cnt[ee]--;}
      }
      if(step-lastImp>1500000){ for(int i=0;i<E;i++)w[i]=1.0; lastImp=step; }
    }
  }
  printf("FINAL %d\n",bestSize); savebest(); return 0;
}
