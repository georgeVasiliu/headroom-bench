#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>
#define N 23
#define V (N*N)
#define MAXE 40000
static int E[MAXE][3]; static int ne=0;
static int adjsz[V]; static int *adjE[V];
static unsigned long long rngs;
static inline unsigned long long rnd(){rngs^=rngs<<13;rngs^=rngs>>7;rngs^=rngs<<17;return rngs;}
static inline int rndint(int n){return (int)(rnd()%(unsigned long long)n);}
static inline double rndd(){return (rnd()>>11)*(1.0/9007199254740992.0);}
int inS[V], cnt[MAXE];
int main(int argc,char**argv){
  double TL = argc>1?atof(argv[1]):30;
  double lam = argc>2?atof(argv[2]):1.2;
  rngs = argc>3?strtoull(argv[3],0,10):88172645463325252ULL;
  rngs ^= (unsigned long long)time(NULL)*2654435761ULL;
  // enumerate edges
  for(int qx=0;qx<N;qx++)for(int qy=0;qy<N;qy++)
    for(int vx=-N;vx<=N;vx++)for(int vy=-N;vy<=N;vy++){
      if(!vx&&!vy) continue;
      int ax=qx+vx, ay=qy+vy, bx=qx+3*vx, by=qy+3*vy;
      if(ax<0||ax>=N||ay<0||ay>=N||bx<0||bx>=N||by<0||by>=N) continue;
      E[ne][0]=qx*N+qy; E[ne][1]=ax*N+ay; E[ne][2]=bx*N+by; ne++;
    }
  // dedupe via sort of sorted triples
  static int TR[MAXE][3];
  for(int i=0;i<ne;i++){int a=E[i][0],b=E[i][1],c=E[i][2];
    if(a>b){int t=a;a=b;b=t;} if(b>c){int t=b;b=c;c=t;} if(a>b){int t=a;a=b;b=t;}
    TR[i][0]=a;TR[i][1]=b;TR[i][2]=c;}
  int cmpf(const void*x,const void*y){const int*a=x,*b=y;for(int k=0;k<3;k++)if(a[k]!=b[k])return a[k]-b[k];return 0;}
  qsort(TR,ne,3*sizeof(int),cmpf);
  int m=0; for(int i=0;i<ne;i++){ if(i&&TR[i][0]==TR[i-1][0]&&TR[i][1]==TR[i-1][1]&&TR[i][2]==TR[i-1][2])continue; E[m][0]=TR[i][0];E[m][1]=TR[i][1];E[m][2]=TR[i][2];m++;} ne=m;
  for(int v=0;v<V;v++) adjsz[v]=0;
  for(int e=0;e<ne;e++)for(int k=0;k<3;k++)adjsz[E[e][k]]++;
  for(int v=0;v<V;v++) adjE[v]=malloc(4*adjsz[v]);
  int tmp[V]; for(int v=0;v<V;v++)tmp[v]=0;
  for(int e=0;e<ne;e++)for(int k=0;k<3;k++){int v=E[e][k];adjE[v][tmp[v]++]=e;}
  fprintf(stderr,"ne=%d\n",ne);
  // best file loading optional: seed with product construction
  int A[10]={0,1,2,5,8,9,10,16,18,21};
  memset(inS,0,sizeof inS); memset(cnt,0,sizeof cnt);
  int cur=0;
  for(int i=0;i<10;i++)for(int j=0;j<10;j++) inS[A[i]*N+A[j]]=1;
  for(int e=0;e<ne;e++){cnt[e]=inS[E[e][0]]+inS[E[e][1]]+inS[E[e][2]];}
  int viol=0; for(int e=0;e<ne;e++) if(cnt[e]==3)viol++;
  for(int v=0;v<V;v++) cur+=inS[v];
  int best=0; int bestS[V]; memset(bestS,0,sizeof bestS);
  if(viol==0){best=cur;memcpy(bestS,inS,sizeof inS);}
  fprintf(stderr,"seed cur=%d viol=%d\n",cur,viol);
  double T=1.0;
  clock_t t0=clock();
  long flips=0;
  double cost = cur - lam*viol;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<TL){
    // cooling cycle
    double phase = (double)(clock()-t0)/CLOCKS_PER_SEC/TL;
    T = 1.4*pow(0.02, phase) + 0.03;
    for(int it=0;it<20000;it++){
      int v=rndint(V);
      int d2=0;
      double delta;
      if(inS[v]){
        for(int i=0;i<adjsz[v];i++) if(cnt[adjE[v][i]]==3) d2++;
        delta = -1.0 + lam*d2;
      } else {
        for(int i=0;i<adjsz[v];i++) if(cnt[adjE[v][i]]==2) d2++;
        delta = 1.0 - lam*d2;
      }
      if(delta<=0 || rndd() < exp(-delta/T)){
        // apply
        if(inS[v]){
          inS[v]=0; cur--;
          for(int i=0;i<adjsz[v];i++){int e=adjE[v][i]; if(cnt[e]==3)viol--; cnt[e]--;}
        } else {
          inS[v]=1; cur++;
          for(int i=0;i<adjsz[v];i++){int e=adjE[v][i]; cnt[e]++; if(cnt[e]==3)viol++;}
        }
        cost += delta;
        if(viol==0 && cur>best){best=cur;memcpy(bestS,inS,sizeof inS);
          fprintf(stderr,"best %d t=%.1f\n",best,(double)(clock()-t0)/CLOCKS_PER_SEC);
          FILE*f=fopen("sa_best.txt","w"); for(int u=0;u<V;u++) if(bestS[u]) fprintf(f,"%d %d\n",u/N,u%N); fclose(f);}
      }
      flips++;
    }
  }
  fprintf(stderr,"done best=%d flips=%ld\n",best,flips);
  printf("%d\n",best);
  FILE*f=fopen("sa_best.txt","w"); for(int u=0;u<V;u++) if(bestS[u]) fprintf(f,"%d %d\n",u/N,u%N); fclose(f);
  return 0;
}
