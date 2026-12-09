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
static int cur=0, viol=0;
static int best=0, bestS[V];
static inline void flip(int v){
  if(inS[v]){ inS[v]=0; cur--;
    for(int i=0;i<adjsz[v];i++){int e=adjE[v][i]; if(cnt[e]==3)viol--; cnt[e]--; }
  } else { inS[v]=1; cur++;
    for(int i=0;i<adjsz[v];i++){int e=adjE[v][i]; cnt[e]++; if(cnt[e]==3)viol++; }
  }
}
static inline int addable(int v){
  for(int i=0;i<adjsz[v];i++) if(cnt[adjE[v][i]]>=2) return 0;
  return 1;
}
static int cand[V];
static void saveBest(){
  if(cur>best && viol==0){best=cur;memcpy(bestS,inS,sizeof inS);
    FILE*f=fopen("lns_best.txt","w"); for(int u=0;u<V;u++) if(bestS[u]) fprintf(f,"%d %d\n",u/N,u%N); fclose(f);
    fprintf(stderr,"best %d\n",best);
  }
}
int main(int argc,char**argv){
  double TL = argc>1?atof(argv[1]):30;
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
  int rounds=0;
  int removed[8], added[64]; int nrem,nadd;
  int saveIn[V]; int saveCur;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<TL){
    // init random greedy maximal
    memset(inS,0,sizeof inS); memset(cnt,0,sizeof cnt); cur=0; viol=0;
    for(int i=0;i<V;i++) cand[i]=i;
    for(int i=V-1;i>0;i--){int j=rndint(i+1);int t=cand[i];cand[i]=cand[j];cand[j]=t;}
    for(int i=0;i<V;i++){int v=cand[i]; if(addable(v)) flip(v);}
    saveBest();
    // LNS
    long inner=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC<TL && inner<20000){
      inner++;
      memcpy(saveIn,inS,sizeof inS); saveCur=cur;
      nrem=0;nadd=0;
      int r;
      unsigned long long q=rnd()%100;
      if(q<70) r=1; else if(q<90) r=2; else r=3;
      for(int it=0;it<r;it++){
        int v=-1;
        if(q<50 && it==0){
          // target a blocked vertex
          int w=rndint(V);
          if(!inS[w]){
            for(int i=0;i<adjsz[w];i++){int e=adjE[w][i]; if(cnt[e]==2){
              int x=E[e][0],y=E[e][1],z=E[e][2];
              int c1=(x!=w&&inS[x]),c2=(y!=w&&inS[y]),c3=(z!=w&&inS[z]);
              v = c1?x:(c2?y:z); if(v==w) v=-1; break; } }
          }
        }
        if(v<0){ do{ v=rndint(V);}while(!inS[v]); }
        if(inS[v]){ flip(v); removed[nrem++]=v; }
      }
      // greedy add
      for(int i=V-1;i>0;i--){int j=rndint(i+1);int t=cand[i];cand[i]=cand[j];cand[j]=t;}
      for(int i=0;i<V;i++){int v=cand[i]; if(!inS[v] && addable(v)){ flip(v); added[nadd++]=v; } }
      if(cur>best && viol==0) saveBest();
      if(cur<saveCur){
        // revert
        for(int i=0;i<nadd;i++) flip(added[i]);
        for(int i=0;i<nrem;i++) flip(removed[i]);
      }
    }
    rounds++;
    fprintf(stderr,"round %d best %d\n",rounds,best);
    if(best>0 && (double)(clock()-t0)/CLOCKS_PER_SEC>TL-3) break;
  }
  fprintf(stderr,"final best %d\n",best);
  printf("%d\n",best);
  return 0;
}
