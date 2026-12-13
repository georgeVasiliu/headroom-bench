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
int cnt[MAXE];
int bestSize=0; int bestSet[MAXV];
clock_t t0; double elapsed(){return (double)(clock()-t0)/CLOCKS_PER_SEC;}
void savebest(){FILE*g=fopen("best.txt","w");for(int v=0;v<V;v++)if(bestSet[v])fprintf(g,"%d %d\n",v/23,v%23);fclose(g);}
// free list
int free_[MAXV],nfree;
int cand[MAXV],ncand;
int inFree[MAXV];
int feasible(int v){for(int k=0;k<adjsz[v];k++){int e=adj[v][k]; if(cnt[e]>=2) return 0;} return 1;}
void addv(int v){inS[v]=1; for(int k=0;k<adjsz[v];k++) cnt[adj[v][k]]++;}
void remv(int v){inS[v]=0; for(int k=0;k<adjsz[v];k++) cnt[adj[v][k]]--;}
int main(int argc,char**argv){
  FILE*f=fopen("edges.txt","r"); if(fscanf(f,"%d %d",&V,&E)!=2)return 1;
  for(int i=0;i<E;i++) if(fscanf(f,"%d %d %d",&edge[i][0],&edge[i][1],&edge[i][2])!=3)return 1;
  fclose(f);
  int deg[MAXV]; memset(deg,0,sizeof deg);
  for(int i=0;i<E;i++) for(int k=0;k<3;k++) deg[edge[i][k]]++;
  for(int v=0;v<V;v++){ adj[v]=malloc(sizeof(int)*(deg[v]+1)); adjsz[v]=0; }
  for(int i=0;i<E;i++) for(int k=0;k<3;k++){ int v=edge[i][k]; adj[v][adjsz[v]++]=i; }
  rs = argc>1? strtoull(argv[1],0,10):12345;
  double maxt = argc>2? atof(argv[2]):30.0;
  t0=clock();
  for(int v=0;v<V;v++) inS[v]=0;
  for(int i=0;i<E;i++) cnt[i]=0;
  // greedy init
  int order[MAXV];
  for(int v=0;v<V;v++) order[v]=v;
  for(int i=V-1;i>0;i--){int j=rnd(i+1);int t=order[i];order[i]=order[j];order[j]=t;}
  int sz=0;
  for(int i=0;i<V;i++){int v=order[i]; if(feasible(v)){addv(v);sz++;}}
  bestSize=sz; for(int v=0;v<V;v++)bestSet[v]=inS[v];
  printf("init %d\n",sz); fflush(stdout);
  int cur=sz;
  long long it=0;
  while(elapsed()<maxt){
    it++;
    // build free set
    nfree=0;
    int type=rnd(6);
    if(type==0){ // random subset
      int k=10+rnd(50);
      for(int i=0;i<k;i++){int v=rnd(V); if(!inFree[v]){inFree[v]=1;free_[nfree++]=v;}}
    } else if(type==1){ // rectangle
      int x0=rnd(23),y0=rnd(23),w=2+rnd(8),h=2+rnd(8);
      for(int x=x0;x<x0+w&&x<23;x++)for(int y=y0;y<y0+h&&y<23;y++){int v=x*23+y; if(!inFree[v]){inFree[v]=1;free_[nfree++]=v;}}
    } else if(type==2){ // row band
      int y0=rnd(23),h=1+rnd(3);
      for(int y=y0;y<y0+h&&y<23;y++)for(int x=0;x<23;x++){int v=x*23+y; if(!inFree[v]){inFree[v]=1;free_[nfree++]=v;}}
    } else if(type==3){ // col band
      int x0=rnd(23),w=1+rnd(3);
      for(int x=x0;x<x0+w&&x<23;x++)for(int y=0;y<23;y++){int v=x*23+y; if(!inFree[v]){inFree[v]=1;free_[nfree++]=v;}}
    } else if(type==4){ // diagonal band
      int d=rnd(45)-22;
      for(int x=0;x<23;x++){int y=x+d; if(y<0||y>=23)continue; for(int e=-1;e<=1;e++){int yy=y+e; if(yy<0||yy>=23)continue; int v=x*23+yy; if(!inFree[v]){inFree[v]=1;free_[nfree++]=v;}}}
    } else { // ball
      int cx=rnd(23),cy=rnd(23),r=2+rnd(4);
      for(int x=0;x<23;x++)for(int y=0;y<23;y++){int dx=abs(x-cx),dy=abs(y-cy); if(dx+dy<=r){int v=x*23+y; if(!inFree[v]){inFree[v]=1;free_[nfree++]=v;}}}
    }
    // remove
    for(int i=0;i<nfree;i++){int v=free_[i]; if(inS[v]){remv(v);cur--;}}
    // recreate greedily by min loss
    for(;;){
      ncand=0;
      int bl=1<<30;
      for(int i=0;i<nfree;i++){int v=free_[i]; if(inS[v])continue; if(!feasible(v))continue;
        int loss=0; for(int k=0;k<adjsz[v];k++){int e=adj[v][k]; if(cnt[e]==1)loss++;}
        if(loss<bl){bl=loss;ncand=0;cand[ncand++]=v;} else if(loss==bl&&ncand<64){cand[ncand++]=v;}
      }
      if(ncand==0)break;
      int v=cand[rnd(ncand)]; addv(v); cur++;
    }
    if(cur>bestSize){bestSize=cur;for(int v=0;v<V;v++)bestSet[v]=inS[v];printf("best %d it=%lld t=%.1f\n",bestSize,it,elapsed());fflush(stdout);savebest();}
    else if(cur<bestSize-2){ // restore best if degraded a lot
      for(int v=0;v<V;v++){ if(inS[v]!=bestSet[v]){ if(inS[v])remv(v); else addv(v);} }
      cur=bestSize;
    }
    for(int i=0;i<nfree;i++) inFree[free_[i]]=0;
  }
  printf("FINAL %d\n",bestSize); savebest(); return 0;
}
