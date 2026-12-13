#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 23
#define V (N*N)
static int E[3][40000]; static int ne=0;
static int *adj[V]; static int adjsz[V];
static int *adjE[V];
static unsigned long long rngs=88172645463325252ULL;
static inline unsigned long long rnd(){rngs^=rngs<<13;rngs^=rngs>>7;rngs^=rngs<<17;return rngs;}
static inline int rndint(int n){return (int)(rnd()%(unsigned long long)n);}
int inS[V], cnt[40000];
static int viol[40000], nviol=0, pos[40000];
static inline void addviol(int e){ pos[e]=nviol; viol[nviol++]=e; }
static inline void remviol(int e){ int p=pos[e]; int last=viol[--nviol]; viol[p]=last; pos[last]=p; }
static inline void flip(int v){
  if(inS[v]){ inS[v]=0;
    for(int i=0;i<adjsz[v];i++){int e=adjE[v][i]; if(cnt[e]==3) remviol(e); cnt[e]--; }
  } else { inS[v]=1;
    for(int i=0;i<adjsz[v];i++){int e=adjE[v][i]; cnt[e]++; if(cnt[e]==3) addviol(e); }
  }
}
int main(int argc,char**argv){
  int timelimit = argc>1?atoi(argv[1]):30;
  // enumerate triples
  for(int qx=0;qx<N;qx++)for(int qy=0;qy<N;qy++){
    for(int vx=-N;vx<=N;vx++)for(int vy=-N;vy<=N;vy++){
      if(vx==0&&vy==0) continue;
      int ax=qx+vx, ay=qy+vy, bx=qx+3*vx, by=qy+3*vy;
      if(ax<0||ax>=N||ay<0||ay>=N||bx<0||bx>=N||by<0||by>=N) continue;
      // avoid duplicates: only accept canonical? use hash-free: require vx>0 || (vx==0&&vy>0) won't dedupe since q varies.
      // Instead: dedupe by only accepting when (vx,vy) is such that the triple's "minimal" rep... 
      // simpler: add all, then dedupe by sorting
      E[0][ne]=qx*N+qy; E[1][ne]=ax*N+ay; E[2][ne]=bx*N+by; ne++;
    }
  }
  fprintf(stderr,"raw edges %d\n",ne);
  // dedupe: sort triples
  // simple: for each triple sort 3 elements then sort all
  static int T[40000][3];
  for(int i=0;i<ne;i++){ int a=E[0][i],b=E[1][i],c=E[2][i];
    if(a>b){int t=a;a=b;b=t;} if(b>c){int t=b;b=c;c=t;} if(a>b){int t=a;a=b;b=t;}
    T[i][0]=a;T[i][1]=b;T[i][2]=c; }
  int cmp(const void*x,const void*y){int*a=(int*)x,*b=(int*)y;for(int k=0;k<3;k++) if(a[k]!=b[k]) return a[k]-b[k]; return 0;}
  qsort(T,ne,3*sizeof(int),cmp);
  int m=0;
  for(int i=0;i<ne;i++){ if(i>0&&T[i][0]==T[i-1][0]&&T[i][1]==T[i-1][1]&&T[i][2]==T[i-1][2]) continue; E[0][m]=T[i][0];E[1][m]=T[i][1];E[2][m]=T[i][2];m++; }
  ne=m; fprintf(stderr,"edges %d\n",ne);
  // adjacency
  for(int v=0;v<V;v++) adjsz[v]=0;
  for(int e=0;e<ne;e++) for(int k=0;k<3;k++) adjsz[E[k][e]]++;
  for(int v=0;v<V;v++){ adjE[v]=malloc(sizeof(int)*adjsz[v]); adj[v]=adjE[v]; adjsz[v]=0; }
  for(int e=0;e<ne;e++) for(int k=0;k<3;k++){ int v=E[k][e]; adjE[v][adjsz[v]++]=e; }
  // init rng
  rngs ^= (unsigned long long)time(NULL)*1000003ULL;
  memset(inS,0,sizeof inS); memset(cnt,0,sizeof cnt);
  int best=0; int bestS[V];
  // random greedy maximal
  int order[V]; for(int i=0;i<V;i++) order[i]=i;
  for(int i=V-1;i>0;i--){int j=rndint(i+1);int t=order[i];order[i]=order[j];order[j]=t;}
  for(int i=0;i<V;i++){int v=order[i];int ok=1;for(int k=0;k<adjsz[v];k++){int e=adjE[v][k];if(cnt[e]>=2){ok=0;break;}} if(ok) flip(v);}
  int cur=0; for(int v=0;v<V;v++) cur+=inS[v];
  if(cur>best){best=cur;memcpy(bestS,inS,sizeof inS);}
  clock_t t0=clock();
  long iters=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < timelimit){
    // try add a random vertex repeatedly
    for(int tries=0;tries<40;tries++){
      int v=rndint(V); if(inS[v]) continue; flip(v); cur++;
      if(nviol==0){ if(cur>best){best=cur;memcpy(bestS,inS,sizeof inS);fprintf(stderr,"best %d (t=%.1f)\n",best,(double)(clock()-t0)/CLOCKS_PER_SEC);} break; }
    }
    // repair: remove random vertex from random violated edge, prefer high conflict
    int guard=0;
    while(nviol>0 && guard++<10000){
      int e=viol[rndint(nviol)];
      int v=0,bc=-1;
      for(int k=0;k<3;k++){int u=E[k][e];int c=0;for(int j=0;j<adjsz[u];j++){if(cnt[adjE[u][j]]==3)c++;} if(c>bc){bc=c;v=u;}}
      flip(v); cur--;
    }
    if(nviol==0 && cur>best){best=cur;memcpy(bestS,inS,sizeof inS);fprintf(stderr,"best %d (t=%.1f)\n",best,(double)(clock()-t0)/CLOCKS_PER_SEC);}
    iters++;
  }
  fprintf(stderr,"final best %d iters %ld\n",best,iters);
  FILE*f=fopen("best.txt","w");
  for(int v=0;v<V;v++) if(bestS[v]) fprintf(f,"%d %d\n",v/N,v%N);
  fclose(f);
  printf("%d\n",best);
  return 0;
}
