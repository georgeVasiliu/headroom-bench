#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 23
#define V (N*N)
#define MAXE 40000
static int E[MAXE][3]; static int ne=0;
static int adjsz[V]; static int *adjE[V];
static unsigned long long rngs;
static inline unsigned long long rnd(){rngs^=rngs<<13;rngs^=rngs>>7;rngs^=rngs<<17;return rngs;}
static inline int rndint(int n){return (int)(rnd()%(unsigned long long)n);}
static int inS[V], cnt[MAXE];
static int best=0, bestS[V];
static inline int addable(int v){
  for(int i=0;i<adjsz[v];i++) if(cnt[adjE[v][i]]>=2) return 0;
  return 1;
}
static void saveBest(int cur){
  if(cur>best){best=cur;memcpy(bestS,inS,sizeof inS);
    FILE*f=fopen("cv_best.txt","w"); for(int u=0;u<V;u++) if(bestS[u]) fprintf(f,"%d %d\n",u/N,u%N); fclose(f);
    fprintf(stderr,"best %d\n",best);
  }
}
static int deg[V]; static int alive[MAXE];
static int cand[V];
int main(int argc,char**argv){
  double TL = argc>1?atof(argv[1]):10;
  rngs = argc>2?strtoull(argv[2],0,10):88172645463325252ULL;
  rngs ^= (unsigned long long)time(NULL)*2654435761ULL;
  for(int qx=0;qx<N;qx++)for(int qy=0;qy<N;qy++)
    for(int vx=-N;vx<=N;vx++)for(int vy=-N;vy<=N;vy++){
      if(!vx&&!vy) continue;
      int ax=qx+vx, ay=qy+vy, bx=qx+3*vx, by=qy+3*vy;
      if(ax<0||ax>=N||ay<0||ay>=N||bx<0||bx>=N||by<0||by>=N) continue;
      int a=qx*N+qy,b=ax*N+ay,c=bx*N+by;
      if(a>b){int t=a;a=b;b=t;} if(b>c){int t=b;b=c;c=t;} if(a>b){int t=a;a=b;b=t;}
      E[ne][0]=a;E[ne][1]=b;E[ne][2]=c;ne++;
    }
  static int TR[MAXE][3];
  for(int i=0;i<ne;i++){TR[i][0]=E[i][0];TR[i][1]=E[i][1];TR[i][2]=E[i][2];}
  int cmpf(const void*x,const void*y){const int*a=x,*b=y;for(int k=0;k<3;k++)if(a[k]!=b[k])return a[k]-b[k];return 0;}
  qsort(TR,ne,3*sizeof(int),cmpf);
  int m=0; for(int i=0;i<ne;i++){ if(i&&TR[i][0]==TR[i-1][0]&&TR[i][1]==TR[i-1][1]&&TR[i][2]==TR[i-1][2])continue; E[m][0]=TR[i][0];E[m][1]=TR[i][1];E[m][2]=TR[i][2];m++;} ne=m;
  for(int v=0;v<V;v++) adjsz[v]=0;
  for(int e=0;e<ne;e++)for(int k=0;k<3;k++)adjsz[E[e][k]]++;
  for(int v=0;v<V;v++) adjE[v]=malloc(4*adjsz[v]);
  int tmp[V]; for(int v=0;v<V;v++)tmp[v]=0;
  for(int e=0;e<ne;e++)for(int k=0;k<3;k++){int v=E[e][k];adjE[v][tmp[v]++]=e;}
  fprintf(stderr,"ne=%d\n",ne);
  clock_t t0=clock();
  int restarts=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<TL){
    restarts++;
    for(int v=0;v<V;v++){deg[v]=adjsz[v];inS[v]=1;}
    memset(alive,1,sizeof(int)*ne);
    int nalive=ne;
    while(nalive>0){
      int md=-1;
      for(int v=0;v<V;v++) if(inS[v]&&deg[v]>md) md=deg[v];
      int nc=0;
      int thr = md;
      if((rnd()%100)<15) thr = md-1;
      for(int v=0;v<V;v++) if(inS[v]&&deg[v]>=thr&&deg[v]>0) cand[nc++]=v;
      if(nc==0) break;
      int v=cand[rndint(nc)];
      inS[v]=0;
      for(int i=0;i<adjsz[v];i++){int e=adjE[v][i]; if(alive[e]){alive[e]=0;nalive--;
        for(int k=0;k<3;k++){int u=E[e][k]; if(u!=v) deg[u]--;}}}
    }
    // augment: try re-adding removed vertices
    for(int i=0;i<V;i++) cand[i]=i;
    for(int i=V-1;i>0;i--){int j=rndint(i+1);int t=cand[i];cand[i]=cand[j];cand[j]=t;}
    memset(cnt,0,sizeof cnt);
    int cur=0;
    for(int v=0;v<V;v++) if(inS[v]){cur++; for(int i=0;i<adjsz[v];i++) cnt[adjE[v][i]]++;}
    for(int i=0;i<V;i++){int v=cand[i]; if(!inS[v]&&addable(v)){inS[v]=1;cur++;for(int j=0;j<adjsz[v];j++)cnt[adjE[v][j]]++;}}
    saveBest(cur);
  }
  fprintf(stderr,"restarts %d best %d\n",restarts,best);
  printf("%d\n",best);
  return 0;
}
